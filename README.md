# futoshiki-blitz

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Qolbyadha14/futoshiki-blitz/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Qolbyadha14/futoshiki-blitz/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki solver for make.fun's Futoshiki Blitz bounty: reads a batch of puzzles (grid size 4–8, givens plus inequality clues) from `/input/<id>.in` and writes the solved grids to `/output/<id>.out`. Lowest CPU time wins.

Method: every cell keeps a bitmask of its possible values and a work queue propagates each shrinkage — a settled cell removes its value from its row and column, and each inequality trims the smaller cell below the larger cell's maximum and the larger cell above the smaller cell's minimum, so bounds travel through empty cells. When the queue settles, rows and columns whose domains changed are scanned for hidden singles and naked pairs. Search branches on the cell with the fewest values left (ties by inequality degree) and tries values least-constraining first. Python 3.13, standard library only, deterministic, no network.
