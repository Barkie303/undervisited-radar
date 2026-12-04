# undervisited-radar

[![make.fun · u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4](https://make.fun/badge/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4.svg)](https://make.fun/bounty/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4?utm_source=github&utm_medium=readme&utm_campaign=u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4)
[![rank](https://make.fun/badge/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4/Barkie303/undervisited-radar/rank.svg)](https://make.fun/bounty/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4)
[![reward](https://make.fun/badge/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4/Barkie303/undervisited-radar/reward.svg)](https://make.fun/bounty/u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4?utm_source=github&utm_medium=readme&utm_campaign=u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4)

Ranks the small games most likely to pass 100,000 visits within 30 days of a
snapshot. For each eligible game (under 25,000 visits) it estimates a
spike-robust level and sustained growth rate from the 14 daily counts —
one-day spikes that fade are truncated away — projects the next 30 days
with growth decaying at a half-life set by the game's favorites share and
session length, and calibrates a breakout probability. The week's platform
drift, read from established games, shifts the projection and the prior.
The number of picks maximises the expected score under a Poisson model of
the week's breakout count, so dead weeks return an empty list and viral
weeks fill all ten slots. Parameters were fitted on the kit's 12 practice
snapshots.

## Run it

```sh
mkdir -p /input /output   # the grader mounts these; locally, point them at a case
python3 main.py           # reads /input/<id>.in, writes /output/<id>.out
```
