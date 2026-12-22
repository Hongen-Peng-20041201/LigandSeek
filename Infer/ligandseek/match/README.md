# Match a region to candidate identities

`match.json` keeps the Find region identifiers and adds candidate identity scores, foreground probabilities, and the selected SMILES. Each region's `identity_scores` array aligns with the top-level `identity_smiles` order. For example, scores `[0.7,1.2]` with `["CCN","CCO"]` give the second score to ethanol.

`match_model.json` records the model's foreground threshold and candidate slots used in scoring. `match/chemistry/` contains regenerated SMILES graphs and symmetry arrays for the supplied candidates.
