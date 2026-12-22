"""只在 CLI 及其阶段子进程中向 stderr 报告进度。计数来自已处理的区域或请求。"""

from collections import Counter
from contextlib import contextmanager, suppress
from contextvars import ContextVar
import os
from pathlib import Path
import re
import shutil
import sys
from threading import Event, Lock, Thread
from time import monotonic


_current = ContextVar("progress", default=None)
_WORKER = "_LIGANDSEEK_PROGRESS"


def _duration(seconds):
    minutes, seconds = divmod(int(seconds), 60)
    return f"{minutes:02d}:{seconds:02d}"


class _Display:
    def __init__(self, stages):
        self.stages = stages
        self.stage = self.label = ""
        self.started = self.reported = monotonic()
        self.log = None
        self.lock = Lock()
        self.stop = Event()
        self.tty = False
        with suppress(OSError, ValueError, AttributeError):
            self.tty = not os.getenv("SLURM_JOB_ID") and sys.stderr.isatty()
        self.width = 0

    def write(self, text, *, inline=False):
        # 只覆盖自己的临时行。重定向和 Slurm 日志始终逐行写入。
        try:
            if inline:
                text = text[:max(1, shutil.get_terminal_size().columns - 1)]
            prefix = "\r" if self.width else ""
            print(prefix + text.ljust(self.width), file=sys.stderr, end="" if inline else "\n", flush=True)
            self.width = len(text) if inline else 0
        except (OSError, ValueError, AttributeError):
            pass  # 诊断流关闭不应影响计算或掩盖原异常。

    def update(self, label, log=None):
        self.read_cryo()
        self.log = log
        if log:
            self.offset = 0
            self.cryo = "CryoAtom2"
            self.bucket = -1
        self.label = label
        self.reported = monotonic()
        self.write("  " + label, inline=self.tty)

    def read_cryo(self):
        """只读原日志新增内容。识别阶段和 tqdm 的局部进度，忽略其他输出。"""
        if not self.log or self.log.name != "cryoatom2.log":
            return
        try:
            with self.log.open("rb") as stream:
                stream.seek(self.offset)
                data = stream.read(256 * 1024)
                self.offset = stream.tell()
        except OSError:
            return
        for line in data.decode(errors="replace").splitlines():
            stage = re.search(r"CryoAtom2 Stage\s*([12])\b", line)
            bar = re.search(r"\b(\d{1,3})%\|[^|]*\|\s*(\d+)/(\d+)", line)
            if stage:
                self.cryo = "CryoAtom2 " + ("RU-Net" if stage[1] == "1" else "Cryo-Net")
                round_id = re.search(r"round\s+(\d+)\s*/\s*(\d+)", line)
                if round_id:
                    self.cryo += f" round {round_id[1]}/{round_id[2]}"
                self.label = self.cryo
                self.bucket = -1
            elif bar and int(bar[1]) <= 100 and bar[3] != "0":
                label = f"{self.cryo} {bar[2]}/{bar[3]} ({bar[1]}%)"
                if self.label == label:
                    continue
                self.label = label
                bucket = int(bar[1]) // 10
                if bucket == self.bucket:
                    continue
                self.bucket = bucket
            else:
                continue
            self.reported = monotonic()
            self.write("  " + self.label, inline=self.tty)

    def refresh(self):
        while not self.stop.wait(1):
            with self.lock:
                if not self.label:
                    continue
                self.read_cryo()
                now = monotonic()
                elapsed = _duration(now - self.started)
                if self.tty:
                    self.write(f"  elapsed {elapsed} | {self.label}", inline=True)
                elif now - self.reported >= 60:
                    self.write(f"  Waiting for an update: {self.label} | elapsed {elapsed}")
                    self.reported = now


@contextmanager
def _monitor(stages):
    display = _Display(stages)
    thread = Thread(target=display.refresh, daemon=True)
    try:
        thread.start()
    except RuntimeError:
        thread = None  # 线程配额耗尽时仍显示由主线程发出的步骤和计数。
    token = _current.set(display)
    try:
        yield display
    finally:
        display.stop.set()
        if thread:
            thread.join()
        _current.reset(token)
        display.read_cryo()
        if display.width:
            display.write("  " + display.label)


@contextmanager
def session(command, until, quiet):
    """按实际执行顺序编号。仅外层 CLI 汇报阶段结束和退出状态。"""
    if quiet or os.getenv("LIGANDSEEK_QUIET") == "1":
        yield
        return
    stages = [command.title()]
    if command in ("run", "infer"):
        stages = ["Prepare", "Find", "Match", "Build"]
        first = 0 if command == "run" else 1
        stages = stages[first:stages.index(until.title()) + 1]
    started = monotonic()
    with _monitor(stages) as display:
        stage(stages[0])
        try:
            yield
        except BaseException as error:
            with display.lock:
                status = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
                display.write(f"{display.stage} {status} | total elapsed {_duration(monotonic() - started)}")
            raise
        else:
            with display.lock:
                display.write(f"Finished in {_duration(monotonic() - started)}")


def stage(name):
    display = _current.get()
    if display and name != display.stage:
        with display.lock:
            display.stage = name
            display.label = name
            display.started = display.reported = monotonic()
            display.write(f"[{display.stages.index(name) + 1}/{len(display.stages)}] {name}")


@contextmanager
def delegate(env):
    """父进程等候时只由当前阶段子进程刷新，避免两条计时提示互相覆盖。"""
    display = _current.get()
    if not display:
        yield
        return
    with display.lock:
        env[_WORKER] = display.stage
        display.label = ""
        if display.width:
            display.write("")
    try:
        yield
    finally:
        with display.lock:
            display.label = display.stage
            display.reported = monotonic()


@contextmanager
def worker():
    name = os.environ.pop(_WORKER, None)
    if not name:
        yield
        return
    with _monitor([]) as display:
        step(f"Loading {name}")
        try:
            yield
        except BaseException:
            with display.lock:
                display.read_cryo()
                display.write(f"  Last step: {display.label}")
                with suppress(OSError):
                    if display.log and display.log.is_file():
                        display.write(f"  See {display.log}")
            raise


def message(text):
    display = _current.get()
    if display:
        with display.lock:
            display.write("  " + text)


def step(label, log: Path | None = None):
    display = _current.get()
    if display:
        with display.lock:
            display.update(label, log)


def count(unit, done, total, detail=""):
    display = _current.get()
    if not display or not total:
        return
    if done == 0:
        display.count_start = monotonic()
    filled = 10 * done // total
    bar = "#" * filled + "-" * (10 - filled)
    text = f"{unit} [{bar}] {done}/{total} ({100 * done // total}%)"
    if detail:
        text += " " + detail
    if 0 < done < total:
        started = getattr(display, "count_start", display.started)
        text += " ETA " + _duration((monotonic() - started) * (total - done) / done)
    step(text)


def request_name(request):
    """在进度行区分同号的 XYZ 位点与 Find 区域."""
    return f"site {request['site_id']}" if "site_id" in request else f"blob {request['blob_id']}"


def docked(results, requests):
    display = _current.get()
    if display:
        done = len(results)
        detail = f"{request_name(requests[done - 1])}: {results[-1]['status']}"
        if done < len(requests):
            active = f"Docking {request_name(requests[done])}"
            detail = active if display.tty else f"{detail} | {active}"
        count("Requests", done, len(requests), detail)


def plan(planned):
    if _current.get():
        requests = sum(item["plan_action"] == "dock" for item in planned)
        message(f"Planned docking requests: {requests}")


def summary(results, path):
    if not _current.get():
        return
    if not results:
        message("No docking requests. Skipping docking.")
        return
    counts = Counter(item["status"] for item in results)
    message("Requests processed: " + ", ".join(f"{key}={counts[key]}" for key in ("success", "partial", "failed")))
    if counts["partial"] or counts["failed"]:
        message(f"WARNING: Incomplete docking results. See {path}")
