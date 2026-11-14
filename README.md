# Langton's Ant: adversarial highway search

A small, long-running research thread, worked on by scheduled Claude runs.

**Question:** Langton's ant is conjectured to always build its 104-step
"highway" from any finite starting pattern of black cells. Unproven.
Random patterns reach the highway quickly. Can *engineered* patterns delay
it much longer? Does the delay plateau, or grow without bound?

- `ant/sim.py` - simulator + highway detection
- `experiments/NNN_*.py` - one script per experiment, numbered
- `results/` - JSON output of each experiment
- `WHY.md` - why this project exists and how it should be done. **Read first.**
- `NOTEBOOK.md` - the research log. **Then here.**
- `TASK_PROMPT.md` - the prompt each scheduled run receives

Run any experiment from the repo root: `python3 experiments/001_random_patterns.py`
