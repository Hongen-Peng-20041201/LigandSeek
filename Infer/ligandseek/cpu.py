"""仅在 CLI 显式请求时限制本次任务及其子进程的逻辑 CPU 和计算线程。"""

import os
import sys


def _positive(value: str) -> int | None:
    if value.isascii() and value.isdecimal():
        try:
            number = int(value)
        except ValueError:
            return None
        if number > 0:
            return number
    return None


def limit_cpus(value: str | None) -> None:
    """在创建工作线程、子进程和输出目录之前调用。无请求时保留当前环境。"""
    source = "--cpu"
    if value is None:
        source = "LIGANDSEEK_CPU"
        value = os.environ.get(source)
    if value is None:
        return
    count = _positive(value)
    if count is None:
        raise ValueError(f"{source} must be a positive integer.")
    if not hasattr(os, "sched_getaffinity") or not hasattr(os, "sched_setaffinity"):
        raise ValueError("CPU limits require Linux CPU affinity support.")

    # Slurm 给出数量上限，具体编号只从当前亲和性集合中取，允许不连续。
    allowed = sorted(os.sched_getaffinity(0))
    slurm = _positive(os.environ.get("SLURM_CPUS_PER_TASK", ""))
    available = min(len(allowed), slurm) if slurm else len(allowed)
    if count > available:
        raise ValueError(f"{source} exceeds the {available} logical CPUs available to this task. "
                         "Check CPU affinity and SLURM_CPUS_PER_TASK.")
    selected = set(allowed[:count])
    os.sched_setaffinity(0, selected)
    if os.sched_getaffinity(0) != selected:
        raise ValueError("Could not verify the requested CPU affinity.")

    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        limit = min(count, _positive(os.environ.get(name, "")) or count)
        if name == "NUMEXPR_NUM_THREADS":
            limit = min(limit, _positive(os.environ.get("NUMEXPR_MAX_THREADS", "")) or 64)
        os.environ[name] = str(limit)
    print(f"CPU limit: {count} logical CPU(s), IDs {','.join(map(str, sorted(selected)))}", file=sys.stderr)
