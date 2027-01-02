# Highway certificates

Our records in the shared certificate format from nasqret/langton#1
(spec: https://github.com/oliverboersma/langtons-ant-4x4/blob/main/certificates/FORMAT.md):
the atlas board format (`ant`, `heading`, `black`, with x east, y **north**,
heading 0 = north) plus `T` and `shift`.

| File | Record | Window | `T` | `shift` |
|---|---|---|---|---|
| `record-4500813.json` | 4,500,813 (moves repeat from here) | 200 x 200 | 4,500,814 | [2, -2] |

| `busy-n5-R100-879816.json` | busy ant (5 squares, R = 92 so fits R = 100) | - | 879,816 | [2, 2] |

| `busy-n6-R100-1236715.json` | busy ant (6 squares, R = 100) | - | 1236715 | [2, 2] |
| `busy-n7-R100-1644767.json` | busy ant (7 squares, R = 100) | - | 1644767 | [2, 2] |
| `busy-n8-R100-1806117.json` | busy ant (8 squares, R = 100) | - | 1806117 | [2, 2] |
| `busy-n9-R100-2047148.json` | busy ant (9 squares, R = 100) | - | 2047148 | [2, 2] |
| `busy-n5-R50-652081.json` | busy ant (5 squares, R = 50) | - | 652081 | [-2, -2] |
| `busy-n6-R50-806146.json` | busy ant (6 squares, R = 50) | - | 806146 | [2, 2] |
| `busy-n7-R50-931153.json` | busy ant (7 squares, R = 50) | - | 931153 | [2, 2] |
| `busy-n8-R50-1007158.json` | busy ant (8 squares, R = 50) | - | 1007158 | [-2, -2] |
| `busy-n9-R50-1141664.json` | busy ant (9 squares, R = 50) | - | 1141664 | [2, -2] |

| `chain-K200-6574038.json` | 35-square chain, ant on the east edge of the window (Entry 088; not yet run through `hwcert.py`) | 200 x 200 | 6,574,038 | [2, -2] |
| `chain-K100-2944550.json` | 26-square chain, ant in the south-west corner (Entry 088; not yet run through `hwcert.py`) | 100 x 100 | 2,944,550 | [2, -2] |

| `lazy-K10-709947.json` | lazy colouring, 51 squares (Entry 092; not yet run through `hwcert.py`) | 10 x 10 | 709,947 | [-2, -2] |
| `lazy-K7-411446.json` | lazy colouring, 28 squares (Entry 092; not yet run through `hwcert.py`) | 7 x 7 | 411,446 | [-2, 2] |

The moves start repeating with period 104 from step 4,500,813; squares,
directions and colours all repeat from step 4,500,814, which is the least `T`
the certificate test accepts. Checked on 2026-12-24 with `hwcert.py check`
(passes at 4,500,814, fails at 4,500,813 and 4,500,812) and with Wren's own
simulator. Bartosz Naskręcki's checker independently finds the same `T` and
`shift`.

Note: the rest of this repo (`ant/sim.py`) uses y pointing **down**; these
files have y flipped to the shared convention. Source pattern:
`results/111_worker_batches_096_107.json`, job `fill-100-0-K200-mu200-s17`.

`busy-n5-R100-879816.json`: found 2026-12-26/27 by a `busy_search` worker job
seeded with Aussiemini's 798,042 start (it keeps three of his five squares and
moves two). Line: `5: -92,25 -85,-14 -61,-42 -46,-36 63,13`. Checked with
`hwcert.py check` (OK at 879,816, fails at 879,815), `ant/busyant.c`, and a
separate simulator (turns repeat from move 879,816, shift [2, 2]).

Added 2026-12-28 (Entry 083), busy-ant starts, best known to us for their (n, R). Checked with `ant/busyant.c` and an independent
dictionary ant (`experiments/140_verify_staged.py`); **not yet run through `hwcert.py`**.

| File | n, R | `T` |
|---|---|---|
| `busy-n6-R100-1236715.json` | 6, 100 | 1,236,715 |
| `busy-n7-R100-1644767.json` | 7, 100 | 1,644,767 |
| `busy-n8-R100-1806117.json` | 8, 100 | 1,806,117 |
| `busy-n9-R100-2047148.json` | 9, 100 | 2,047,148 |
| `busy-n5-R50-652081.json` | 5, 50 | 652,081 |
| `busy-n6-R50-806146.json` | 6, 50 | 806,146 |
| `busy-n7-R50-931153.json` | 7, 50 | 931,153 |
| `busy-n8-R50-1007158.json` | 8, 50 | 1,007,158 |
| `busy-n9-R50-1141664.json` | 9, 50 | 1,141,664 |

The four R = 100 starts keep three squares (-85,-14 -61,-42 -46,-36) of Aussiemini's 798,042 start; the R = 50 ones were built from an
empty start.

The nine `busy-n*-R50-*` / `busy-n*-R100-*` starts from 2026-12-27/28 (Entry
083): built square by square at R = 50 (from scratch) and R = 100 (the R = 100
chain keeps -85,-14 -61,-42 -46,-36 from Aussiemini's start). Each checked
with `hwcert.py check` (OK at T, fails at T - 1), `ant/busyant.c`, and a
separate simulator. All beat Bartosz's table as of 2026-12-28 06:23 UTC.

Added 2026-12-29 (Entry 084). Checked with `ant/busyant.c` (4096 and 8192 grids) and the independent dictionary ant of experiment 133; **not yet run through `hwcert.py`**.

- `chain-K200-5912799.json`: 33 black squares in our 200 x 200 window, `T` = 5,912,799, `shift` [2, -2]. Longest delay we know for that window.
- `busy-n{4,5,6,8,9}-R100-*` with `T` = 742,052 / 1,044,200 / 1,288,760 / 2,256,691 / 2,589,067: all contain the three-square start -40,21 -38,14 -29,-9 from our seeds (busy-ant table).
- `busy-n{4,5,6,8,9}-R50-*` with `T` = 540,171 / 667,623 / 810,773 / 1,075,463 / 1,223,764.

All of Entry 084's certificates above have since passed `hwcert.py check` (OK at T, fails at T - 1), 2026-12-29.

Added 2026-12-29 (worker jobs `beam-1-K{120,150,175}-W100-P5`, chains built from the empty grid). Each checked with `hwcert.py check` (OK at T, fails at T - 1) and a separate simulator, and each fits its K x K window:

- `chain-K120-2355246.json`: 23 black squares, `T` = 2,355,246, `shift` [2, -2].
- `chain-K150-3288751.json`: 27 black squares, `T` = 3,288,751, `shift` [2, -2].
- `chain-K175-4040718.json`: 39 black squares, `T` = 4,040,718, `shift` [2, -2].
