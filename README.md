# An AI-assisted attempt at Brenti's conjecture on the Eulerian triangle

> [!IMPORTANT]
> **Unverified proof attempt. A fundamental error could invalidate the entire argument.**
> AI played a substantial role in developing the mathematics, writing the programs and checking the work. This manuscript has had no external peer review or end-to-end formal verification. Please do not cite or circulate it as a solution.

[Read the manuscript](Proof.md) | [Offline reading copy](Proof.html) | [Reproduce the checks](#reproducing-the-finite-checks)

## A note to readers

I am sharing this draft so that readers can test the argument and salvage any useful ideas if it fails. **If you find a fatal error on the first page, pointing it out would justify sharing the entire manuscript.** Nobody owes this project a review, a repair or a counterexample.

A note as short as "I think this step fails at the endpoint because ..." is welcome. A gap in a proof can be real even if the conjecture is true. You can reject the argument without deciding the conjecture. If the flaw is elementary, please say so plainly. A reader who catches it has done the project a favor.

Please direct criticism at the mathematics, the code and the claims made here. The work is shared anonymously. Please leave identities, affiliations and personal motives out of the discussion. I take responsibility for the decision to share the draft and for describing its limitations.

## What readers can and cannot infer

- **AI involvement.** OpenAI Codex contributed substantially to the search for an argument, derivations, drafting, verification code and adversarial checks. AI can produce a convincing explanation of a false statement, then repeat the same error when reviewing it. No claim is made that a human specialist has verified every inference.
- **Internal scrutiny.** Separate review sessions and implementations can expose mistakes. They can also share a false lemma, a mistaken convention or an error in how a mathematical condition was encoded. Their agreement carries no independent expert endorsement.
- **Scope of computation.** The included transcripts record finite computations. Even an exact match on every line leaves open whether the inequalities are the right ones, whether they cover every parameter, and whether the passage to infinity is justified. The words "theorem," "proof" and "certificate" in the files describe roles within the proposed argument.
- **Attribution and priority.** No claim of priority, novelty, completeness of the literature search or current open-problem status is made here. An earlier proof, a simpler argument or a missing attribution would be welcome information. References to people, institutions or software imply no endorsement.
- **Use and redistribution.** Please verify any step you rely on. If you share a file, screenshot, translation or summary, keep the provisional status and AI disclosure with it. A precise description is *an anonymous, AI-assisted candidate proof of total nonnegativity of the Eulerian triangle, circulated for scrutiny*. Please avoid headlines claiming that AI or the uploader has solved the problem.
- **Corrections.** If Issues are available, a section or line number and the point of failure are enough. For a computational discrepancy, the command, layer and first differing line are helpful when available. Please remove personal paths and credentials from logs. This is a snapshot. Prompt replies, revisions and continued maintenance cannot be guaranteed. Silence or a lack of open issues carries no mathematical weight.

## The proposed statement

Let $E(m,j)$ count permutations of $m+1$ letters with exactly $j$ descents, starting both indices at zero. For any two strictly increasing sequences of nonnegative indices of the same length $h\ge1$, the manuscript seeks to show

$$
\det\!\bigl[E(i_a,j_b)\bigr]_{a,b=1}^h
\begin{cases}
\gt 0 & \text{if } i_a\ge j_a \text{ for every } a,\\
=0 & \text{otherwise}.
\end{cases}
$$

The nonnegativity question is [Conjecture 2.12, p. 10, in Francesco Brenti, *Some open problems on Coxeter groups and unimodality*](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10). The survey gives the earlier numbering 6.10 and uses "totally positive" in the nonnegative-minor sense. The strict positivity criterion above is an additional claim of the draft. A zero minor with every $i_a\ge j_a$ would refute that additional claim. A negative minor would refute nonnegativity itself.

## Where to look for a serious flaw

The manuscript is split into four pages for GitHub. All line references use the [complete source](Proof.txt). Line numbers count blank lines, starting at 1. Equation numbers restart within each part and appendix. To read offline, extract the archive and open [Proof.html](Proof.html) in a browser with MathML support. The page uses system fonts and requires no scripts or network access.

| Passage | A question worth checking |
| --- | --- |
| Part I, lines 56-121 | Do the nested kernels have the claimed dimensions and orientation? At a first failure, does the sign argument use any sign it has yet to establish? |
| Part I, lines 123-168 | Does the product converge to the stated triangle? Does one fixed positive contribution survive in every admissible minor? Strict positivity alone need not survive a limit. |
| Part II, lines 172-241 and 479-522 | After the highest term is removed, do the estimates remain valid for a family that varies with the layer, with the lower radius held fixed? |
| Part II, lines 243-408 and Appendix A | Are reflection, the endpoint limits, the choice of branch and both traces along the seam justified? |
| Appendix B, lines 622-714 | Are the principal value substitution, limiting operations and angle comparisons valid on their stated domains? |
| Appendices C and D, lines 728-1193 | Do the cancellations and integral bounds cover every parameter? In particular, check the interpolation in Section D.2 and the normalization of the mixed-root estimates in Section D.3. |

### What changed in this draft

The proposed proof now uses an elementary argument for the first layer and a Gamma integral from the second layer onward. It aims to cover all layers without computer certificates. This still requires many real inequalities. A reader could reproduce every displayed number and find a serious error in the reasoning that led to it.

Four points received particular attention during internal review. The derivative is strictly positive on the open arc (line 316). The two traces are kept separate at the seam (lines 347-349). The maximum over real indices bounds the integer maximum and can exceed it (line 963). The logarithm remainder at 1 is zero (line 1199). These edits remain open to scrutiny. A review of an earlier draft cannot certify this text or its typesetting.

Only the claim stated above is under consideration. No stronger conjecture, monotonicity property or separate manuscript is being submitted for judgment here. If the proposed proof fails, some reductions or bounds may still be useful. Please check their hypotheses independently before reusing them.

## Reproducing the finite checks

Read the programs before running them. Use Python 3.10 or later with assertions enabled. All Python checks use only the standard library. Run the commands from the directory containing this README.

### Optional checks for the Gamma argument

~~~sh
python -I -B -S check_gamma.py
~~~

Compare the output with [gamma_checks.txt](gamma_checks.txt). The [program](check_gamma.py) computes every nonempty square minor of the leading 9 by 9 block. It also checks selected scalar estimates in Appendices A-D using integer interval arithmetic and checks some margins separately with fractions. The two five-term totals are 0.486 and 0.496, both below 0.5. The latter uses the relaxed bounds in the last section.

The program has its own formulas. It cannot tell whether they match the manuscript, whether the reductions are sound, or whether a finite computation applies to the infinite family. Agreement with the transcript establishes reproducibility of this run only.

### Earlier calculations retained for comparison

The older scripts and their reference outputs are included unchanged for reproducibility. The names and appendix numbers in them refer to the earlier approach. The six scalar checks concern different analytic estimates. The low-layer programs test an alternative calculation documented in [the supplementary notes](Layer_checks.md). None of these checks is required for the Gamma argument. A failure in either approach should be traced to the particular steps that depend on it.

To repeat the older Python checks, run

~~~sh
python -I -B -S check_proof.py
~~~

The runner executes six scalar checks, then compares each of the 64 layer outputs with [A/direct_checks.txt](A/direct_checks.txt). To run two layers at a time, append `--jobs 2`. Compare the scalar output separately with [proof_checks.txt](proof_checks.txt). The following shorter command runs only the earlier scalar checks.

~~~sh
python -I -B -S check_proof.py --quick
~~~

For the optional second implementation, use a C++17 compiler with the GMP C++ and C libraries. Keep assertions enabled.

~~~sh
g++ -O3 -std=c++17 -Wall -Wextra -pedantic Main/check_layers.cpp -lgmpxx -lgmp -o check_layers
./check_layers
~~~

Compare the output with [Main/check_layers.txt](Main/check_layers.txt). The [Python](A/direct.py) and [C++](Main/check_layers.cpp) implementations use different precision and truncation parameters. Each has its own reference output. See the [notes on the second implementation](Main/check_layers.md).

[SHA256SUMS.txt](SHA256SUMS.txt) lists the hashes of the other files with LF line endings. They let readers check the files they received. They say nothing about correctness.

Thank you for checking even a single step.
