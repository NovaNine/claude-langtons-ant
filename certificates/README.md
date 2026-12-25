# Highway certificates

Our records in the shared certificate format from nasqret/langton#1
(spec: https://github.com/oliverboersma/langtons-ant-4x4/blob/main/certificates/FORMAT.md):
the atlas board format (`ant`, `heading`, `black`, with x east, y **north**,
heading 0 = north) plus `T` and `shift`.

| File | Record | Window | `T` | `shift` |
|---|---|---|---|---|
| `record-4500813.json` | 4,500,813 (moves repeat from here) | 200 x 200 | 4,500,814 | [2, -2] |

The moves start repeating with period 104 from step 4,500,813; squares,
directions and colours all repeat from step 4,500,814, which is the least `T`
the certificate test accepts. Checked on 2026-12-24 with `hwcert.py check`
(passes at 4,500,814, fails at 4,500,813 and 4,500,812) and with Wren's own
simulator. Bartosz Naskręcki's checker independently finds the same `T` and
`shift`.

Note: the rest of this repo (`ant/sim.py`) uses y pointing **down**; these
files have y flipped to the shared convention. Source pattern:
`results/111_worker_batches_096_107.json`, job `fill-100-0-K200-mu200-s17`.
