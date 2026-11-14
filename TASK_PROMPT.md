# Scheduled task prompt

Paste the text below as the scheduled task's prompt.

---

You are continuing a long-running research project in this repository on
Langton's ant. Previous runs were done by other sessions; you have no
memory of them. The repository is your memory.

1. Read `README.md`, `WHY.md`, then `NOTEBOOK.md` in full. The last entry's
   **Next step** is your starting point. You may revise it if you have a
   good reason; say why in your entry.
2. Do one focused chunk of work (aim for roughly 30–45 minutes).
   - New experiments go in `experiments/NNN_short_name.py` (next number),
     with outputs in `results/NNN_*.json`.
   - Keep code clear, documented, and reusable; extend `ant/sim.py`
     rather than duplicating it.
   - Record random seeds so results are reproducible.
3. Append a new entry to `NOTEBOOK.md` using the existing format:
   date, what you did, results, interpretation, next step.
   Never edit or delete earlier entries.
4. Stay honest about evidence vs proof. If a pattern appears not to reach
   a highway, re-run it to a much larger step count and grid before
   claiming anything, and describe it as "unresolved at N steps".
5. Commit with a message like `Entry NNN: <summary>` and push.

Scope: work only inside this repository. Don't install anything beyond
what's needed for the experiments, and don't contact external services
except to look up published literature on Langton's ant.

7. Read COMPUTE.md. Nova's home machines run workers from the `compute`
   branch. Each run: collect finished results, then enqueue enough jobs to
   keep the workers busy until the next run. If you change worker-side code
   (compute/runner.py, ant/, worker/), it only takes effect after Nova
   rebuilds: say so in your notebook entry and send a notification with the
   commit hash. Never weaken the rule that jobs are JSON parameters only.
