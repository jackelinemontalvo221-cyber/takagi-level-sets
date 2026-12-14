# The descriptive complexity of Takagi level sets

Second research draft of 13 December 2026. The author and affiliation fields are open.
The mathematical arguments await external review. Priority has not been established.

## Changes from the first draft

- The branch statement is restricted to the chosen finite set of indices. Uniqueness of the continuation without further returns is asserted at completed operation boundaries.
- Lemma 5.2 now starts with a three-digit word from the state S. Both constructions use three steps per full scale, with only the first step differing. No 128-digit starting word or 11-digit adjustment is needed.
- Lemma 5.3 gives necessary and sufficient conditions for the specified family of words. It determines the shortest admissible tail within that family.
- The new coding changes the numerical example. The first 119 base-four digits in Appendix A determine the first 40 decimal places. The first draft remains a separate construction.

## Files

- `Takagi-level-sets.pdf` is the 16-page reading copy.
- `main.tex` includes the diagram, the tables and all references.
- `verify.py` reads the appendix of `main.tex` and checks the finite transitions with integer arithmetic.
- `verification.txt` records the actual run, including SHA-256 digests of the paper, source and script.

## Reading guide

1. Theorems 1.1 and 1.2 state the classification and its stronger tree realization. Section 2 reduces both results to the finite operation in Proposition 2.1. Figure 1 shows which paths return.
2. Sections 3–5 prove Proposition 2.1. In reviewing the construction, track the multiplicity of each prefix, even after two states coincide. An upper endpoint may survive temporarily. The inequalities (5.1) and the final loading word in Section 5.3 are important for eliminating these candidates.
3. Corollary 6.1 localizes both reductions to the same compact set of irrational heights of Hausdorff dimension zero. Proposition 6.2 compares the two ranks associated with balanced words.
4. Appendix A gives the small transitions and the common 119-digit base-four prefix. The displayed decimal digits alone do not determine the rank of a height.

## Rebuilding

Extract the files into one directory. With a full TeX Live installation, run the following command in that directory three times to settle the links and references.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -jobname=Takagi-level-sets main.tex
```

The reading copy was built using pdfLaTeX from TeX Live 2025. The job name and build time can change the PDF hash. No external figure, BibTeX database or network connection is required.

## Reproducing the finite checks

Use Python 3.10 or later with the standard library and assertions enabled.

```sh
python -B verify.py
```

The program parses all rows in Table 2. Changing their LaTeX formatting may require adapting the parser. The three checks are as follows.

1. Enumerate both horizontal bits at every step with signed slopes and retain the full return history. Also check the listed positions where extra candidates appear and disappear.
2. Test intersection with the open interval of heights specified by the word, working directly with horizontal cells and sums of binary digit counts. This counts prefixes and records returns without using the residual-state recurrence.
3. Substitute each printed horizontal address into the endpoint formula (2.1) to check its terminal slope and integer.

For the range computation, let `F_e(t) = T(t) + e t`. For a nonnegative integer `e`, its minimum is zero and its maximum is `e + (2/3) 2^(-e)`. Indeed, reflection reduces the excess over `e` to the maximum of `T(t) - e t`. Each of the first `e` summands of `T(t)` is at most `t` and the remaining tail is at most `(2/3) 2^(-e)`. Equality holds at `t = 2^(-e)/3`. Reflection gives the corresponding formula for negative slopes.

Further tests sample the families in Sections 3 and 5, including a boundary case outside the private-prime hypothesis. The code also checks what happens when the run of zeros in the return step is shortened or extended by one digit. The tests use smaller parameters than the full index construction.

The phase tests check all trailing-zero offsets for indices 3 through 12, both choices of the final zero, and four times the index in candidate tail lengths starting at zero. The joint tests cover both compatible and incompatible sets of indices over two common periods. The large-slope tests use the explicit formula for the initial run of zeros and enumerate the suffix. The argument for removing the upper candidate is in Section 5.1.

These computations check finite examples. The uniform assertions for arbitrary parameters, the passage to infinite paths, and the descriptive-set-theoretic conclusions depend on the mathematical proofs.
