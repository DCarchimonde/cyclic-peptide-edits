# CP1 single-parent check

[Hosono et al., Fig. 2c](https://pmc.ncbi.nlm.nih.gov/articles/PMC10023679/) supplied the highest mean PAMPA option (MP4) among the five backbone N-methyl variants, as fixed in [the input specification](../../configs/hosono_2023_top1.json). No bar heights were digitized. The table contains the first choices returned from the local B_13 run of the code at `60d8cc18579431786c7cdda8215d4efa8d124f58`.

The reported run read 16 fitted heads. CP1 and all five variants matched the original snapshot, with one linked series. The eight-fold mean ranks picked MP1 for both heads. The one fold excluding the linked series from training and validation picked MP3 (chem_site) and MP2 (explicit_edit). Neither recovered MP4. The full-snapshot identity check does not establish which compounds entered supervised training. This is one linked case, with a 1/5 uniform random first-choice probability. No additional independent series or trials enter the benchmark.
