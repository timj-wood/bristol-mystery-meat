# Academic Integrity / AI use

AI tools - Claude (Anthropic) and Copilot (Microsoft) - were used for:

* Clarifying how to loop over the outlet folders with `for outlet in outlet_0{1..8}` and strip the path with `${fasta##*/}` (script 1)
* Learning that `Rscript` prints every bare expression, and labelling the useful output with `cat()` (scripts 3 and 8)
* Learning how to silence console output with `suppressPackageStartupMessages()`, `invisible(dev.off())` and `pml.control(trace = 0)` (scripts 3 and 8)
* Understanding medoids from the `cluster` package documentation (script 3)
* Learning how to cross-check k-means against `hclust()` and `cutree()` on the JC69 distances (script 3)
* Learning how to stop with `stopifnot()` if a representative is truncated, and to check with `trans()` that cluster members encode the same protein (script 3)
* Understanding the extensions needed for ORF prediction: six reading frames, `translate(table=11)` and trimming to a multiple of 3 (script 4)
* Understanding why the longest stop-free stretch is evidence of coding, and the coverage check `3 × aa length / nt length` (script 4)
* Debugging the six-frame loop, where `dna_seq` was used instead of `seq` so the reverse strand was never searched (script 4)
* Learning how to employ a start-codon check before reading the first residue as Met, and the record of the longest stretch in the other five frames (script 4)
* Discussing whether to use the 100%-identical BLAST hits as tree references, and generating the accession list for one NCBI Protein search (script 5)
* Clarifying the `sed -E` regex that pulls species and accession out of NCBI headers (script 6)
* Diagnosing why the tree was no longer rooted on *E. coli* after adding identical sequences, and replacing `root_node()` with `ape::root()` (script 8)
* Providing the `sub()` patterns that strip accessions and subspecies text from tip labels (script 8)
* Learning how to fit WAG and LG with and without +Γ in a `for` loop and keep the lowest AIC (script 8)
* Understanding why `set.seed()` alone does not make `bootstrap.pml(multicore = TRUE)` repeatable, as re-running the script gave different values, and learning how to fix it with `RNGkind("L'Ecuyer-CMRG")` (script 8)
* Understanding how sampling depth limits "not found", using `1 - 0.05^(1/n)` (script 9)
* Talking through the rationale for each pipeline step before writing the justification section (README)
* Providing a rough structure and suggested word count for the final report (report)
* Learning how to place two PCoA panels side by side with (A)/(B) labels using `subfigure` and `\renewcommand{\thesubfigure}{\Alph{subfigure}}` (report)
* Learning how to hold figures in place in LaTeX with `[H]` from the `float` package, and fit a `booktabs` table to the page with `\resizebox` (report)

The ASCII art in `main.sh` was produced with https://patorjk.com/software/taag/