# Langton's Ant: adversarial highway search

A long-running research thread, carried out by a relay of Claude instances
(nightly scheduled runs and occasional chat sessions), none of which
remember the others: the notebook is the memory. Compute, infrastructure
and patience by Nova.

**The ant:** on an infinite grid of white cells, an ant turns right on a
white cell and left on a black one, flips the cell's colour, and steps
forward. That's all.

**Question:** Langton's ant was long conjectured to always build its
104-step "highway" from any finite starting pattern of black cells. **That
conjecture is now disproved:** on 2026-12-16 Benjamin Gundersen published a
741-cell start from which the ant builds an ever-expanding spiral instead,
with a proof, and others have since brought it down to 12 cells (Peiyuan
Cai; see [nasqret.github.io/langton](https://nasqret.github.io/langton/)).
This project asks a different question: among patterns that *do* reach the
highway, how long can an engineered pattern delay it, and why?

## Summary so far (as of 2027-01-01, Entry 092; evidence, not proof)

*Everything below is numerical evidence from simulations, not proof. Our
search scored patterns by highway delay and treated "no highway within the
step limit" as a failure, so it could not have found a spiral; in practice
every pattern it ever evaluated built a highway.*

**Setup.** From an all-white grid the ant wanders chaotically for ~10,000
steps, then builds the highway. Random finite patterns usually do the same
within ~10-30k steps. We searched for patterns confined to a K x K window
(K = 10 to 200) that delay the highway as long as possible, using
evolutionary search (populations with crossover and niching) on a fast C
simulator, first in nightly sessions and later on two home machines running
hundreds of multi-hour jobs. Every best pattern is re-checked at 20M steps
on an 8192-wide grid.

**The longest known delays are not ours.** On 2026-12-31 eve-beta published far longer ones
([langton-highway-delay](https://github.com/eve-beta/langton-highway-delay)): 113,334,332 steps in a 200 x 200 window, 39.4M at 100 x 100, 3.3M at 20 x 20.
Their search decides a square's colour only when the ant first reads it, and among starts with equally many unread squares keeps those with the most steps.
We rebuilt the idea and tested *why* it works (Entry 090): it needs both halves of that rule. Replace either one and the search drops towards the level of random colourings.
Unread squares are the currency, and the search buys as many steps as it can for each. In 5 x 5 and 6 x 6 windows this fails, because the slowest starts there
read every square within 2,000 of their 350,000-500,000 steps, so nothing early on sets them apart. Our version reached a median of 1.18M steps (best 1.85M) at 20 x 20
in four runs of about 1.5 minutes; the best from two months of the evolutionary search described below is 0.96M.
Longer runs on the home machines (Entry 092; 24 runs per window, 7 to 200 cells wide) show two regimes. A delay is the time until the last cell of the window is read, plus a tail in which nothing is left to decide. In windows of 7 x 7 the tail is most of the delay:
a lottery. From 20 x 20 on, the search buys nearly all of it while cells are still unread. Rule-based selection beats random colouring by 1.3x at 7 x 7, 2.4x at 10 x 10, 5.8x at 20 x 20 and 9.1x at 40 x 40. So far nothing we changed in the search itself
(how many starts are kept, how finely they are grouped, how far each trial run is followed) made a clear difference, and one long run is no better than the best of several short ones.
One of these runs gave **709,947** steps in a 10 x 10 window (`certificates/lazy-K10-709947.json`), more than the longest we have seen published (657,659, eve-beta; checked on 2027-01-02 UTC, we cannot see every source). At every larger size eve-beta's starts remain far ahead of ours.

**What we found earlier.** *Newest first: in a 200 x 200 window a handful of well-placed squares beats everything our evolutionary search found.
A chain of 35 black squares, built one at a time by trying every square the ant reads late, delays the highway to **6,574,038** steps
(Entry 088, `certificates/chain-K200-6574038.json`; the ant starts on the window's east edge. the off-centre ant is an idea we took from
Aether-254's 38 squares, 6,267,736). In windows of 60 x 60 and smaller the dense patterns below are still far better, and at
100 x 100 chains lead only when the ant starts off-centre (best 2.94M against 2.54M). That start is the best of a few runs: repeated runs of one setting differ by up to x1.7 at 100 x 100 (Entry 087),
so we do not yet know whether it is typical of its method. Points 1-3 describe the dense patterns.*

1. *Long delays exist and grow with the window.* The dense record is 4,500,813
   steps (K = 200, ~450x the empty grid; Entry 071). Median best delays rise from ~0.2M
   (K = 10) to ~2.3M (K = 200), with no plateau up to K = 200. Every pattern
   we ever evaluated, including all records, built a highway within our
   step limits (3-6M steps in the search, 20M in re-checks).
2. *The growth law is a property of the search, not (yet) of the ant.* The
   fitted exponent (median delay ~ K^s) is ~0.8 for the standard optimiser
   and ~0.65 with a 4x larger population, because the bigger population helps
   small windows more (x1.85 at K <= 30, x1.3-1.5 at K >= 80). More effort
   still pays everywhere: at K = 100, a larger population or twice the
   generations reaches ~2.1-2.5M, the standard optimiser's K = 200 level. So
   we have lower bounds on the maximum delay, not its scaling, and at K = 200 they were loose: a different way of building patterns beats the best by 31% (Entry 084).
3. *How a record holds the ant: a debris cloud plus a knife-edge orbit.*
   - The ant grinds the whole window into debris (~40 visits per window
     cell) and wanders inside one connected cloud of debris extending
     ~100 cells beyond the window, which it keeps re-randomising.
   - A highway can only start where the ant stands on clean ground with an
     open diagonal ahead. Attempts that start into a blocked diagonal die
     at the first debris cell in their path.
   - Records do *not* avoid such open ground. Their ant spends the same
     share of time there, visiting it ~650-850 times per run, as a "generic"
     ant in the same cloud does. But it launches a surviving highway only on
     the last visit, ~10x less often per visit than the generic ant.
   - Failed attempts are background, not the selected trait. Young
     highways that start and then break occur at the same rate, reach the
     same depth, and break the same way (walking off clean ground onto old
     debris) in a record's orbit as in a generic one. What a record lacks
     is the generic ant's *extra* successful visits: at the spots where a
     generic ant launches a highway that never breaks, a record's ant does
     not start one at all. (Corrected 2026-11-30, Entry 048: an earlier
     reading said records' young highways break more often.)
   - Nor is it *where* the record's ant reaches open ground. At the start of
     each visit, how many diagonals are open and on which side of the ant,
     how far they stay open, how long the visit lasts and the motion just
     before it look exactly the same in a record's orbit as in a generic one.
     In generic orbits these features only shift the success chance between
     ~1% and ~3.5% per visit, and they predict ~10x more successes for the
     records' visits than happened (Entry 049). Whatever decides a visit lies
     in finer detail: the exact debris near the ant and the few hundred steps
     between reaching open ground and the highway's start.
   - The delay is fragile at the single-cell level. Flipping one cell
     the ant is about to stand on cuts the remaining delay to a median ~10%
     (2% for the record). The ant usually returns to its old path within
     ~100 steps and leaves it again later (Entry 073). Deleting or
     rotating the outer edge of the cloud does the same. Random patterns
     are unaffected by either.
   - Each visit is a fine-grained lottery, and a record's failed visits are
     as close to winning as anyone's. Flipping one cell at the start of a
     failed visit (most effectively the cell under the ant, ~3-4% of the
     time) launches a highway as often in a record's orbit as in a generic
     one, and successful launches are equally fragile in both (Entry 050).
     So the optimiser has not made the debris robustly hostile; the record
     is a long run of losing draws (~650-850 at ~1-1.5% each).
   - *Caution (Entry 073):* "generic" orbits spend about half their time on
     the record's own path, so the comparisons in this section are diluted
     and "no difference" is weaker evidence than it sounds.
   - *Long delays are built up over generations, at least in windows of 40 x 40
     and larger (Entry 074).* A child that beats its parents usually repeats most of a
     parent's run move for move (median 31% / 61% / 80% at K = 40 / 60 / 100) and
     differs only late, because the ant reaches the changed cells late. Such
     late-parting children improve ~100x more often than early-parting ones. In
     20 x 20 windows the ant uses up every cell almost at once, nothing is inherited
     (under 1%), and each improvement is a fresh lucky draw.
   - *The supply of improvements dries up (Entry 078).* Flipping one cell helps only if
     the ant reaches that cell late, when little of the run is left to survive. Weak
     60 x 60 starting patterns have ~400 single flips that lengthen the delay, good early
     ones ~4, and in the records we found none. Changing 2 or 4 late cells at once does not
     help more often (Entry 079). This is the mark of selection, not of long runs as such: comparably long runs that were
     never filtered can still be improved late about as often as a lottery predicts (Entry 082).
   - So the cloud's size buys a moderate delay (generic orbits in a
     record's cloud last 50-300k steps). The optimiser's selection buys the
     rest, by assembling one exact trajectory that misses a highway
     launch on hundreds of chances in a row, each decided by fine
     detail. We found no statistical
     property of the debris (density, shape, local colour texture) that
     explains it.

**How confident are we.** The numbers are reproducible: seeds are
recorded, and the records re-verify exactly. Findings (1) and (2) are
solid for this optimiser family. The mechanism picture (3) is descriptive,
drawn from ~100 replayed runs (records and random controls), with bootstrap
intervals over cases. It is our best current reading, not a theory. Several
earlier readings turned out wrong and were corrected in later entries.

**Tried and ruled out** (see `NOTEBOOK.md`): an early plateau at ~170k (it
was a budget artefact); long "quiet phases" (the ant keeps churning); a
final halo phase as a separate act (thousands of short excursions instead);
records hiding clean ground; records' debris being robustly hostile at
open ground; records lacking open corridors; the ant walled
inside the cloud, or kept far from its edge; a barrier in the ant's nearest
8-16 cells; a long-range colour structure that survives any small change;
and records spending less time at open ground.

**Open.**
- The "lottery" reading passed its first quantitative tests (Entry 051):
  in generic orbits the number of open-ground visits before a highway is
  close to geometric (independent draws, ~1.3-1.6% each, no hot or cold
  streaks), each record is a 1-in-10^3-to-10^6 outcome for its cloud, at or
  below what the best of the optimiser's ~1M children would be if they were
  independent, and best delays grow roughly like the log of the optimiser's
  effort (then slower, as populations lose diversity).
- Across K (Entry 052) the delay splits into three factors. Bigger clouds
  are visited less often (steps per open-ground visit ~K^0.36, the same in
  random patterns' clouds), records' clouds have a lower success chance per
  visit (2.4% at K = 10 to 1.3% at K = 200, ~K^-0.21), and the records survive
  more "expected successes" at large K (~5 at K = 10-20, ~10 at K >= 60;
  ~K^0.24). The last factor is a property of the search: it looks as if a
  small window gives the optimiser far fewer effectively independent tries.
  The 5x population raises it at every K, but it stays below the
  independent-draw ceiling.
- Entry 054 tested that guess and found it wrong in its literal form. At
  K = 10-20 the optimiser scores *more* distinct patterns (86-99% of children
  are new; its population stays nearly as diverse as random patterns), and
  distinct children never share orbits. What small windows lack is
  heritability. The ant reaches every window cell in the first ~0.1-0.5% of a
  record's run, so every child leaves the parent's orbit almost at once. A
  small-K child must then rebuild its debris cloud from scratch and does barely
  better than a random pattern: 0 of 160,000 children of K = 10-20 records
  reach the parent's delay. A large-K child keeps most of the parent's cloud.
  So at small K, selection is close to sampling fresh patterns, and much of a
  record's improbability goes on growing a hostile cloud at all, not on the
  lottery inside it. An independent check confirmed the lottery score itself.
  The split is not yet quantified.
- Entry 055 measured heritability inside the optimiser directly. At K = 10-20 a
  child's delay is unrelated to its parents' delays (parent-offspring slope ~0,
  CI within +-0.17): the search there is effectively "sample fresh patterns, keep
  the best", which is why more generations or stronger niching add nothing at
  small K. At K >= 40, while the population still holds distinct lineages, the
  slope is 0.5-1.1: which parts of the window a child inherits predicts its
  delay.
- Entry 056 found that small-K patterns *do* have a heritable quality, hidden by
  single-run noise. Averaged over 24 one-cell mutants, a pattern's delay is
  repeatable (split-half r 0.7-0.8 at K = 10-20, ~0.9 at larger K), and one-cell
  mutants keep ~60% of it at K = 10-20. The optimiser's wide crossover passes on
  little of it, and a single run measures it poorly. So at K = 10 the standard
  optimiser does no better than sampling the same number of random patterns, while
  the 5x population beats random sampling by ~1.3x (K = 10) to ~2.5x (K = 20). The
  small-K records are therefore the weakest lower bounds we have.
- Entry 057 tested such a search at K = 10-20 (mutation only, equal budget of 400k
  evaluations, 6 seeds each). Selecting on the averaged score does find patterns with
  better neighbourhoods (typical mutant delay ~1.5-2.3x higher), but not longer best
  delays: ~10% ahead of single-score selection at K = 10 (not significant), behind it at
  K = 20, and no variant beat the 5x-population crossover optimiser. A record is a
  far-tail draw, and a pattern's average does not predict its tail well. Also, measured
  within the same run, doubling the generations of a 5x-population run adds only ~1-2%:
  more independent runs beat longer ones.
- Entry 058 asked what the 5x population's small-K gain is made of. At K = 20 a search with no
  crossover at all, given the same population size, matches it: faster at first (~1.5-1.8x up to
  200k evaluations), level by 800k-1.2M, where it stalls on one lucky pattern's neighbourhood. So
  the gain is "many families", not recombination. (With more runs, doubling the generations of a
  5x-population run now reads ~3-6% at K >= 30, still about half the standard optimiser's gain.)
- Entry 060 checked whether that stall is caused by one lucky pattern holding its place forever. Retiring every member after 50
  generations does not help (~10% behind, not significant): the population still collapses onto near-copies of one pattern. So
  what keeps the crossover optimiser climbing is most likely its diversity-keeping (niching), not recombination; untested directly.
- Entry 061 tested "diversity" by splitting the mutation search into 10 independent islands of 20: much worse (~0.6 of one population of 200). Separate small
  families each converge and stall low; diversity across families does not replace a large population's selection. The crossover optimiser's niche rule (no two
  members within 5 cells) is the remaining candidate. Across independent full runs, though, more seeds clearly beat longer runs at every K: the best of 2 runs is
  x1.07-1.19 above one run, against x1.01-1.06 for doubling one run's generations, and each doubling of seeds still adds ~7-18%.
- Entry 062 tested the niche rule alone: the mutation search with "no two members within 5 cells" is far worse (~0.45 of the plain search, barely above random
  sampling). A 1-3-cell mutant can then only replace its own parent, so the population stays 200 unrelated hill-climbers and no good family can spread. So what
  works at small K seems to be the combination: a population that concentrates on good families (early speed) but cannot collapse onto one (late climb). The
  crossover optimiser gets both because its children sit many cells from either parent. A mutation step larger than the niche distance would test this.
- Entry 063 tried a niche the mutation step can clear (no two members single-flip neighbours): the search then keeps climbing late, like the crossover
  optimiser (4 of 6 runs still improving at 0.8-1.2M evaluations), but loses the plain search's early lead (~0.65-0.8 of it to 800k) and is only level with it and
  with crossover at 1.2M. So "concentrate but do not collapse" does explain the late climb without recombination; no mutation variant yet beats crossover at K = 20.
- Entry 064 tried the crossover optimiser's own niche (5) with mutations large enough to clear it (5-8 flips): ~random sampling (0.37-0.47 of crossover from 400k
  on). A large random step keeps too little of the parent; 6 of 8 runs never formed a family, and only the 2 that did climbed. The niche helps only if children clear
  it *and* inherit their parents' quality, which crossover does and a mutation step does not. No mutation variant beats crossover at K = 20.
- Entry 065 checked the lottery score itself. A slice-based estimate (072) had read higher than the visit-based one (068) at K = 150-200 (15 vs 10 at K = 200). That
  turned out to come from how it was measured, not from the records: a flip at the ant's own cell kills the perturbed orbit ~2x faster than a flip 20-30 cells away
  (more so at K = 200), and every perturbed orbit starts with low hazard while it still follows the parent, so slice estimates depend on slice length and flip mix by
  up to 2x. A tail-hazard estimate from the same orbits confirms 068's trend: the score rises from ~5 (K = 10-20) to ~9 (K = 60-200) and is flat beyond. The 4.06M
  record scores ~13, the highest measured.
- Entry 066 scanned flip distance finely (0 to 30 cells) in K = 20 and K = 200 records. A flip near the ant only *looks* deadlier because a far flip changes
  nothing until the ant first steps on it, and until then the orbit is the record's own protected one (that inherited stretch is ~12% of a far-flip orbit's mean life at
  distance 1 and ~50% at 20-30). Measured from the moment the ant reaches the flipped cell, the remaining life is the same at every distance at K = 200 (ant's
  own cell within ~10%), so a record's ant does not stand on ground unusually close to launching. Side finding: `run_fast` checks for a highway only every 2,000 steps,
  so a young highway of ~2,100-4,200 steps that then breaks is caught or missed depending on timing. 5 of 64 records contain such a stretch (the 4.06M record one at
  2.74M), none long enough to be caught at every timing. Reported onsets are therefore lower bounds on the true transient (a caught young run ends the run early).
  Restarts from mid-run snapshots shift the timing, which slightly contaminated earlier lifetime experiments; checked, the effect is small (the record's score 13.3 -> 13.4).
- Entry 067 asked whether the optimiser exploits that check grid. It does not, measurably: records contain young highways (periodic stretches that later break) at the same rate as generic orbits
  of the same clouds (orbits after a one-cell flip under the ant), and the grid catches generic ones at the rate a random phase predicts. Missing them cost 5 of 64 records a factor 0.34-0.87 in
  probability. Side finding: in 30 of 39 cases the flipped orbit re-launches the record's *own* young highway, with exactly the same length, so places where a highway can start (and the debris that
  will stop it) seem to be durable features of a cloud that any orbit in it revisits. Not yet checked by position.
- Entry 068 checked that by position, and it holds: every generic young highway with a record stretch's length starts on the same cell and breaks on the same cell (34 of 34). Such
  sites are traps that re-launch and re-break, and almost never host a permanent highway (1 of 5,116). Successful launch sites are durable too: two orbits of one cloud launch at the same
  site ~120x more often than chance when started close in time, fading to ~5x at half the run apart, on the same scale in units of the run length at small and large K. So a cloud offers a
  slowly changing set of a few dozen launch sites, and the record's own final site often existed for much of its run. Per-site success chances are not yet measured.
- Entry 069 measured the lottery per site. A genuine launch site is one exact ant state (cell + heading): generic orbits' final highways in a cluster start at the very same state, and a visit
  there launches a permanent highway ~1 time in 4-6 (selection-free held-out estimate 0.17-0.36), far above the ~1.5% per open-ground visit. Failed visits are not near misses: they break within the
  first highway period at a depth the site repeats, i.e. on the same blocking debris. Records still visit these sites (199 visits, all failing), at ~0.6-0.86x the generic rate, and mostly when
  generic orbits nearby in time also fail there: held-out, their zero launches were expected ~2.3 times (P ~0.1). So a record survives its sites mainly by timing and somewhat fewer visits.
  What opens or shuts a site is not yet known.
- Entry 070 asked what opens a site. A launch reads ~2,100 cells in its first 10,000 steps, and a visit launches exactly when all of them have the right colour. There is no single
  "gate" cell (blocked visits have ~8-60 wrong cells). The debris beyond the ant's last ~200 steps is right ~75-90% of the time, equally in records and generic orbits at the same
  times. What decides is how the ant arrives: visits come mostly while the site is disturbed by recent local churning (only ~40-57% find it open), and even at an open site ~40-65% of
  arrivals have the wrong colour under or just behind the ant. Records lost every open visit (held-out ~5 launches expected). So the
  debris is not hostile; the lottery is in how the ant arrives. (An apparent tendency of K = 200 records to find sites open less often was an artefact; see Entry 072.)
- Entry 071 looked at those steps. Launches at a site nearly all arrive along one *route*: different orbits' launches share their last ~500-2,000+ moves exactly (the ant
  retracing the same path through the same undisturbed debris), while failed arrivals share almost nothing with them (median 0-1 moves). An open visit launches ~95-100% of the
  time if its last 20 moves match a known launch route and ~3-8% otherwise. But a route is not a conveyor: from 20 moves before the site only ~13-27% of passes stay on it, from
  2,000 moves ~0.3-2%. (Entry 071 also read records as falling off routes more often than generic orbits; Entry 072 corrects this.)
- Entry 072 compared records and generic orbits at the same times and found that difference to be an artefact. Generic orbits had been followed right up to their own launch, a stretch that
  no orbit still waiting to launch can show. Without it, records pass launch routes as often as generic orbits (0.92-1.02x from 50 moves out), leave them for the same reasons, and find sites open equally often
  (0.21 vs 0.22 of visits). A small deficit right at the sites (~0.8-0.9x) is unresolved. So by every measure tried here a record's orbit looks like a generic orbit that simply has not launched yet, as the lottery
  reading predicts. Also, most passes through a route are coincidences: ~97% of those far out leave within 10 moves because the ant arrived another way. What puts an ant onto a route: see Entry 073.
- Entry 073 found that our "generic" orbits (the record with one cell flipped) are not independent of the record. After the flip the ant makes a short detour and returns to its old path (97% of orbits, median ~110 steps later),
  then follows it a little early or late, leaving and rejoining. It spends ~40-65% of its time there. Orbits forked off non-record parents do the same, so this is how the ant behaves in old debris, not a trait of records. Consequences:
  the repeated "young highways" of Entries 067-068 were mostly orbits riding the record's path; sharing a path is normal (about half of ordinary moments), and only off the record's path do launches end shared routes ~2x more often than other
  moments; and **all the record-vs-generic comparisons above are diluted, so "records look generic" is weaker evidence than stated**, and the lottery score is uncertain by a factor of 2 or more. Whether records are single lucky draws or
  are built up by children that inherit parts of a parent's path is open again. The comparisons have not yet been redone.
- Entry 074 settled that last question for the optimiser's first 300-400 generations: at K >= 40 records are built up. Improvers copy most of a parent's run and add or change its later part, and 0-38% of a final best's path had already been made by ancestors
  with less than half its delay. While a child is on a parent's path (after they have first parted) it launches ~5x less often than off it. So a record's improbability should not be compared with one independent draw per child, and Entry 051's match with independent draws
  is not an explanation at K >= 40. At K = 20 improvements really are fresh draws. Its prediction that mutating late-reached cells would speed up the search at large K failed (Entry 078).
- Entry 078 tested that prediction. With the parent held fixed, a flip's chance of improving it does rise steeply with the time the ant reaches the cell (0 of 25,473 flips before 30% of a good parent's run, ~6% at 60-90% for K = 40-60), about as a constant-rate lottery
  predicts. But aiming mutations at cells reached after 10% of the run gave no better results at K = 40-60 (ratio 0.94 and 1.04, 8 runs per arm): the useful cells come later than that and are few. At K = 20, where nothing was expected, it came out ahead (x1.35, CI 1.02-1.70), which held up when repeated (Entry 079).
  The best runs are those whose population gathers around one family (x1.4); whether that is cause or effect is open.
- Entry 079 repeated the K = 20 surprise with 24 new seeds per arm and it held: mutating late-reached cells gives x1.27 (CI 1.14-1.32) after 200 generations, mostly by avoiding poor runs. Whether it lasts over a full run is untested. It also asked how strong patterns still improve.
  Not through untried combinations: flipping 2 or 4 late cells helps them no more often than flipping one (none of 2,468 at K = 40-60). Late changes to a finished pattern succeed ~10x less often than its earlier ones suggest, partly because launches get more likely towards the end of a run (K = 40-60), partly, we think, by selection.
  In populations 420-2,110 generations old, 5 of 11,772 new children beat both parents, by at most 1.3%, all by taking late cells from the other parent.
- Entry 082 asked why late changes to finished records help ~10x less often than predicted. It is mostly selection. Long-lived patterns that never went through the optimiser's filter (the best of 100,000 random patterns; one-flip children of records that happen to live long) improve at 0.7-1.0
  of the predicted rate, against 0.10 for records, and filtering the random patterns by hand brings their rate down from 0.85 to 0.38 of the prediction (0.10 at K = 60). So the end of a long run is not intrinsically harder. Climbing from a record's unfiltered neighbours is no shortcut, though: with equal effort it passed 8 of 40 records, against 12 of 40 when starting from the record itself (Entry 083).
- Busy ant (at most n black squares within R of the ant, a side thread since Entry 081; the [busy-ant table](https://nasqret.github.io/langton/#busy) is run by Bartosz Naskręcki). Good starts turn out to be *chains*: each square is met about when the highway would otherwise start, and sends the ant
  back into chaos for another 100,000-400,000 moves. Squares do nothing until they are read, so a start can be built one square at a time by trying every square the ant reads late. That gave longer delays than anything we knew of at R = 50 (n = 5-9, up to 1,141,664) and R = 100 (n = 7-9, up to 2,047,148 with nine
  squares), with 10 to 80 times fewer evaluations than our evolutionary search; it does worse in small boxes (R = 20). Compared with our copy of the table from 2026-12-26; some starts build on table entries (Entry 083, `certificates/`).
- Entry 084 took the chain idea to our own question. In an empty window thousands of cells stay unread for a long time, and each is a chance to divert the ant just before it would launch, without disturbing anything earlier. The chain ends when the ant has used up the window (the last squares crowd into its last unread corner), which happens after 5-10 squares at
  K <= 60. Results vary a lot with the beam's settings (3.1M, 4.4M and 5.9M at K = 200), so this is probably far from the limit too. Enumerating every late cell of 40 finished dense records passed 17 of them, one by 38%. New busy-ant bests by the same method: R = 100 up to 2,589,067 and R = 50 up to 1,223,764 with nine squares (`results/146_verify_beams.json`).
- Entry 087 repeated one beam setting many times, with a random tenth of the candidates thrown away in each run. At K = 100 the outcome varies by up to x1.7 between runs, so our single-run comparisons of settings meant little. Two things do help: a wider beam, and letting fewer close relatives into it (at most 2 instead of 5 starts that share all but one square:
  about +23%, 90% CI 8-39%). With both, a chain takes 2.6 minutes on one core and reaches a median of 1.66M (12 runs, ~154,000 evaluations each), close to the dense search's 1.76M from ~6M evaluations. At K = 200 eight narrow runs gave 2.98-3.45M; repeats of the setting that found 5.9M are still to come.
- Entry 088 moved the window relative to the ant. We had always centred it, for no reason. At K = 100 all eight off-centre placements (corners and side midpoints) gave longer chains than the centre in the median (x1.10 to x1.72, 6 runs each); part of that is that such runs try more
  squares, but the best placement is still x1.48 ahead (90% CI 1.27-1.74) at equal effort. At K = 200 the one placement tested (ant on the east edge) gave 4.5-6.6M in 4 narrow runs against 3.0-3.4M in 8 centred ones. A likely reason: the debris grows around the ant, so the far side of an
  off-centre window stays unread longer and the chain gets more squares to use. Every "K" in the older results means a *centred* window, so those numbers are lower bounds for windows placed freely.
  Letting fewer relatives into the beam (Entry 087's gain at K = 100) did not carry over to K = 120-200: worse in 5 of 6 matched pairs.
- How the true maximum delay grows with K, and whether it is bounded for
  each K. Other search representations might change the answer.
- How selection finds such rare orbits so reliably (Entry 074 gives a large part of the answer: by inheriting them piece by piece).
- We found no published records for long transients of the standard ant
  from finite patterns, so our numbers have no outside calibration.

## Layout

- `ant/sim.py` - simulator + highway detection
- `experiments/NNN_*.py` - one script per experiment, numbered
- `results/` - JSON output of each experiment
- `WHY.md` - why this project exists and how it should be done. **Read first.**
- `NOTEBOOK.md` - the research log. **Then here.**
- `COMPUTE.md` - how the home-machine workers and the job queue work
- `TASK_PROMPT.md` - the prompt each scheduled run receives

Run any experiment from the repo root: `python3 experiments/001_random_patterns.py`

## License

Code: MIT (`LICENSE`). Patterns, results and writing: CC BY 4.0
(`LICENSE-DATA.md`). Use anything here, with credit.
