# Academic Integrity / AI use

AI tools - Claude (Anthropic) and Copilot (Microsoft) - were used during this project. The following prompts were used (some have been summarised, as the chats included too many prompts):

```
In Bash, I have eight directories named outlet_01 to outlet_08, each
containing FASTA files. Two syntax questions:

1. How can I loop over these numbered directories without typing each
   name out? Is there a shorthand for a numeric range in a for loop?

2. Inside the loop I have a variable holding a full file path
   (e.g. outlet_01/seq050.fasta). How do I strip the directory part so
   I'm left with just the filename, using shell syntax rather than an
   external command?

Please explain how each piece of syntax works rather than writing the
script for me.
```

```
I'm running an R script from the terminal with `Rscript` (written in
RStudio), and the console output is cluttered and hard to read. Two
questions:

1. Why do values appear in the output when I haven't called `print()`?
   Which lines of a script get printed automatically when run with
   `Rscript`, and how does that differ from running the script with
   `source()`?

2. What is the standard way to label the output I do want to keep, so
   it's clear what each value is? How does `cat()` differ from
   `print()` and `message()` for this?

Please explain how these behave rather than editing my script for me.
```

```
My R script (run with `Rscript`) prints a lot of console output I don't
want, and I'd like to understand how to silence each kind:

1. Loading packages with `library()` prints startup messages. How do I
   suppress these, and how is that different from `suppressMessages()`
   or `suppressWarnings()`?

2. After saving a plot to file, `dev.off()` prints something like
   "null device 1". Why does it print that, and how do I stop a
   function's return value appearing in the console?

3. Fitting a maximum likelihood tree with phangorn (`pml()` /
   `optim.pml()`) prints optimisation progress at every step. Is there
   an argument that controls how much of this is shown?

Please explain how each approach works rather than editing my script
for me.
```

```
I've attached the documentation for the R `cluster` package. Using it,
please help me understand medoids:

1. What is a medoid, and how does it differ from the centroid that
   k-means uses?

2. How does `pam()` define and find medoids, and what do the relevant
   parts of its output (e.g. `medoids`, `id.med`, `clustering`)
   contain?

3. Can a medoid be identified from a distance matrix alone, and why
   might a medoid be a sensible "most representative" member of a
   cluster?

Please point me to the relevant sections of the documentation and
explain the concepts rather than writing code for my analysis.
```

```
In my R script (script 3) I've clustered DNA sequences with k-means on
PCoA coordinates derived from JC69 pairwise distances. I'd like an
independent check that the groups are real rather than an artefact of
k-means. Questions:

1. Is hierarchical clustering a reasonable cross-check, and why does it
   count as independent of k-means?

2. How does `hclust()` work on a distance matrix? What do the linkage
   methods (e.g. average, complete) mean, and does it matter which I
   use here?

3. How does `cutree()` turn the tree into group assignments, and what
   is the difference between cutting by `k` and by `h`?

4. The cluster numbers from the two methods won't match up. What is
   the standard way to compare the two sets of assignments?

Please explain the functions and concepts rather than writing the code
for my script.
```

```
In my R script I've clustered DNA sequences (using the `cluster`
package) and picked one representative per cluster for downstream ORF
prediction. I want to add sanity checks before carrying on. Questions:

1. How can I make the script halt with an error if a condition isn't
   met, for example if a representative is shorter than the other
   sequences in its cluster (i.e. truncated)? How does `stopifnot()`
   work, and how does it differ from `stop()` inside an `if`?

2. My sequences are stored as a `DNAbin` object. Is there a function
   for translating them to amino acids in R, so I can check that the
   members of a cluster encode the same protein as their
   representative? What do I need to know about reading frame and
   genetic code arguments when using it?

Please explain the functions and how they behave rather than writing
the checks for me.
```

```
I've attached example code from a Biopython workshop that finds ORFs
by searching a sequence for ATG start codons. I need to adapt and
extend it myself for bacterial protein-coding sequences where I don't
know the strand or reading frame. Questions:

1. What does the workshop code miss by only scanning for ATG on the
   given strand? What are the six reading frames, and how do I get the
   reverse strand frames in Biopython?

2. The sequences are bacterial. Does the genetic code used for
   translation matter, and what does the `table` argument of
   `translate()` change (e.g. table 11 vs the default)?

3. When I translate a frame, Biopython warns about a partial codon.
   Why does that happen, and what is the correct way to handle a
   sequence whose length isn't a multiple of 3?

Please explain the concepts and the relevant Biopython functions so I
can extend the workshop code myself, rather than rewriting it for me.
```

```
In this Python ORF prediction script (attached) I translate all six
reading frames of each representative sequence and need to decide
which ORF to carry forward. Questions:

1. Why is the longest stretch without a stop codon taken as evidence
   that a frame is the real coding frame? What would I expect the
   non-coding frames to look like, and roughly how often do stop
   codons turn up by chance?

2. My sequences are described as a protein-coding region rather than a
   whole gene, so the ORF may have no start or stop codon inside the
   sequence. How should that change how I choose the ORF?

3. Is there a simple way to quantify how much of the nucleotide
   sequence the chosen ORF accounts for, so I can report it as a check
   on the selection? What value would I expect for a sequence that is
   coding along its whole length?

Please explain the reasoning rather than writing the code for me.
```

```
I've attached the script for a six-frame ORF loop. It runs without
errors, but every ORF it reports comes from the forward strand, and
the results for the three reverse frames are identical to the forward
ones. I expected the reverse complement to be searched as well.

Can you help me see why the reverse strand isn't being searched?
Please point out which line is the problem and explain why it causes
this, so I can fix it myself, rather than rewriting the loop.
```

```
Two questions about this ORF selection script (attached), which picks 
the longest stop-free stretch across six reading frames:

1. Bacteria can use alternative start codons such as GTG and TTG,
   which are read as Met at initiation but translate as Val or Leu
   elsewhere. My sequences may be partial, so the chosen ORF might not
   begin at a true start. How should I check whether the first codon
   is actually a start codon before treating the first residue as Met?
   How does Biopython's `translate()` handle this (e.g. the `cds`
   argument and the start codons listed in a codon table)?

2. To justify my choice of frame, I'd like to show how it compares
   with the alternatives. Is recording the longest stop-free stretch
   in each of the other five frames a sensible way to do that, and
   what difference between the chosen frame and the rest would count
   as convincing?

Please explain the approach rather than writing the code for me.
```

```
I've run BLASTP on my predicted protein sequences and need to choose
four reference sequences per representative for a phylogeny. Two questions:

1. Several of my top hits are 100% identical to my query. What are the
   arguments for and against using identical hits as tree references?
   What do they add to a phylogeny, and what should I weigh up if I
   also want taxonomic breadth among the references? I'll make and
   justify the selection myself; I'd like to understand the
   considerations.

2. Once I've chosen my accessions, I'd like to retrieve them all from
   NCBI Protein in one search rather than one at a time. How should a
   list of accession numbers be formatted in the search box to do
   that, and how do I then download the results as a single FASTA
   file?

Please explain rather than choosing the references for me.
```

```
I'm using `sed -E` to rewrite NCBI protein FASTA headers, which look
like this:

>WP_000000000.1 protein name [Genus species]

so that each header keeps only the species and the accession, for use
as tree tip labels. I'd like to understand the regex I'm using:

[the preliminary sed command was pasted here]

1. What does `-E` change compared with plain `sed`?

2. How do the capture groups `( )` and the back-references `\1`, `\2`
   work in the replacement?

3. How does the pattern match the accession (everything up to the
   first space) and the species inside the square brackets? Why do the
   brackets need escaping, and what does `[^]]*` or `[^ ]+` mean?

4. How do I make sure it only changes header lines and leaves the
   sequence lines alone?

Please explain each part of the pattern rather than rewriting the
command for me.
```

```
I've pasted the tree-building part of the R script below. It
previously produced a tree rooted on my E. coli outgroup. After I
added some reference sequences that are identical to my
representatives, the plotted tree is no longer rooted on E. coli, even
though I haven't changed the rooting code, which uses `root_node()`.

[code was pasted here]

1. Why would adding sequences change where the tree is rooted? Could
   it be related to how the rooting function identifies the root
   (e.g. node numbers changing), or to the zero-length branches that
   identical sequences create?

2. What is the standard way to root a tree on a named outgroup tip so
   that it doesn't depend on the number or order of tips? How does
   `ape::root()` work, and what do its `outgroup` and `resolve.root`
   arguments do?

3. How can I confirm in R that the tree really is rooted on the
   outgroup?

Please explain the cause and the relevant function so I can fix the
script myself, rather than rewriting it for me.
```

```
In my R tree-plotting script (attached), the tip labels contain accession 
and subspecies text, which I don't want.

I want to tidy them for the figure by removing the accession numbers
and the subspecies/strain text, leaving just the species name (and the
outlet/group label for my own sequences).

What `sub()` patterns would do this? Please explain each part of the
regex, including:

1. How `sub()` differs from `gsub()`, and when I'd need each.
2. How to match an accession such as WP_000000000.1, including the
   optional version number.
3. How to match everything after the species name (e.g. "subsp. ..."
   or "strain ...") to the end of the string.
4. How to make sure the patterns don't alter my own sequences' labels.
```

```
In the R script attached, I'm estimating a maximum likelihood tree
from a protein alignment with phangorn. Rather than assuming one
substitution model, I'd like to compare a few and choose between them.
Questions:

1. What do the WAG and LG amino acid models represent, and what does
   adding +Γ (gamma-distributed rate variation) change? In phangorn,
   which arguments of `pml()` and `optim.pml()` control the model and
   the gamma component (e.g. `model`, `k`, `optGamma`)?

2. How does AIC let me compare these fits, and why is the lowest value
   preferred? Is it fair to compare models with different numbers of
   parameters this way?

3. What is the general pattern in R for fitting several models in a
   `for` loop, storing each fit and its AIC, and then keeping the best
   one? How does this compare with using phangorn's `modelTest()`?

Please explain the functions and the pattern with a short generic
example, rather than writing the loop for my script.
```

```
In my R script (script 8) I run `bootstrap.pml()` from phangorn with
`multicore = TRUE`. I call `set.seed()` at the top of the script, but
each time I re-run it the bootstrap support values on the tree come
out slightly different. Questions:

1. Why doesn't `set.seed()` make the bootstrap repeatable when it runs
   on multiple cores? What happens to the random number stream when
   the work is split across parallel processes?

2. What is the standard way to get reproducible random numbers in
   parallel R code? What does `RNGkind("L'Ecuyer-CMRG")` change, and
   where does it need to go relative to `set.seed()`?

3. How can I verify that the results are now repeatable, and would
   they still match if I ran with a different number of cores or with
   `multicore = FALSE`?

Please explain the behaviour rather than editing my script for me.
```

```
In the attached R script, I tabulate which sequence groups were found
at which food outlets. Some groups were not found at some outlets, but
each outlet only has a small number of sequences (roughly 8 to 16).

1. How much can I conclude from a group not being found at an outlet
   with so few samples? Is "not found" the same as "absent"?

2. Is there a standard way to quantify this, for example the highest
   prevalence a group could have at an outlet and still plausibly be
   missed in n samples? Where does the calculation come from, and what
   assumptions does it make?

3. How would I compute that for each outlet's sample size in R?

Please explain the reasoning behind the method so I can decide whether
to use it.
```

```
I'm about to write the reflection section of my README, which has to
explain why I chose the tools and analytical approaches in my pipeline
and the rationale for key methodological decisions. Before I write it,
I'd like to talk through my reasoning for each step to check I
understand it properly.

My pipeline steps and choices are all attached.

For each step, please:

1. Ask me why I made that choice, and tell me if my reasoning has gaps
   or is incorrect.
2. Point out any alternatives or limitations I should be aware of, so
   I can decide whether to mention them.
3. Explain any concept I've got wrong.

Please don't write the justification text for me. I'll write the
section myself afterwards.
```

```
I'm writing the final report for a bioinformatics analysis pipeline
assignment (a simulated food-poisoning outbreak investigated through
sequence clustering, ORF prediction, BLASTP, multiple sequence
alignment and phylogenetics).

The report must contain: abstract, introduction, methods, results,
discussion, conclusion and references, plus the URL of my GitHub
repository. It needs three figures (a PCoA plot coloured by outlet, a
PCoA plot coloured by inferred group, and a rooted phylogenetic tree),
each with a caption and referred to in the text.

The limit is 1,500 words, which covers only the introduction, methods,
results, discussion and conclusion. The abstract, references and
figure captions are excluded.

Can you suggest a rough structure for the report and a sensible word
count for each section that fits the limit? Please include where the
figures and any tables would best sit, and what each section should
aim to cover in general terms.

Please give a template only; I'll write the content myself.
```

```
I'm writing my report in LaTeX and want to show my two PCoA plots as
one figure with two panels side by side, each with its own label, and
a single overall caption. Questions:

1. What is the standard way to place two images side by side as
   sub-panels of one figure? Which package provides the `subfigure`
   environment, and how do the width arguments and `\hfill` control
   the layout?

2. By default the panels are labelled (a) and (b). How do I change
   this to capital letters, (A) and (B)? What does
   `\renewcommand{\thesubfigure}{...}` do, and where should it go?

3. How do I label and cross-reference each panel separately in the
   text (e.g. "Figure 1A")?

Please explain how the commands work with a short generic example.
```

```
Two LaTeX layout questions for my report:

1. My figures keep floating away from the text that refers to them,
   sometimes onto a later page. Why does LaTeX move figures, and what
   do the placement options such as `[h]`, `[t]` and `[!htbp]` do? Is
   there a way to force a figure to stay exactly where I put it, and
   what are the downsides of doing so?

2. I have a table made with `booktabs` that is wider than the page and
   runs into the margin. What are the options for making it fit? How
   does `\resizebox` work, what package does it need, and how does it
   compare with alternatives such as a smaller font or `tabularx`?

Please explain how the commands work with a short generic example.
```


```
I'm writing an R script that installs the packages my pipeline needs,
to be run once from the terminal with `Rscript`. It works when I run
the same commands in the RStudio console, but I'm having trouble
getting it to work with `Rscript` on Linux. Questions:

1. `install.packages()` stops with an error about no CRAN mirror being
   set. Why does this happen under `Rscript` and not in RStudio, and
   how do I set a mirror inside the script?

2. On Linux I get an error that the library is not writable. Why is
   that, and what does the R console do about it interactively that
   `Rscript` can't? How do `.libPaths()`, `R_LIBS_USER` and
   `file.access()` relate to setting up a personal library?

3. Installs on Linux are much slower than on my own machine. Why, and
   is there an option that speeds up compiling from source?

4. When a package fails to install, the script carries on. Does
   `install.packages()` raise an error or only a warning, and how can
   I check afterwards that a package is really available?
   What does `requireNamespace()` do compared with `library()`?

5. How can I skip packages that are already installed, so the script
   is safe to rerun?

6. One package is only on GitHub. How does
   `remotes::install_github()` work, and what does its `upgrade`
   argument control?

Please explain how each of these behaves so I can write the script
myself, rather than writing it for me.
```

```
I've pasted the text of my GitHub README below. Please check it for
spelling, grammar and punctuation errors only.

List each error with the original text and the suggested correction,
so I can make the changes myself. Please don't rewrite or rephrase
sentences, change the content or structure, or alter any code, file
names or commands.

[README text pasted here]
```


The ASCII art in `main.sh` was produced with https://patorjk.com/software/taag/

All code and text in this repository and the accompanying report are my own work. AI was used only to explain concepts and syntax, suggest a report structure, and check my reasoning. 