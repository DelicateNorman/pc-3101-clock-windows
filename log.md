# Work log (UTC)

17 December 2026. This records the mathematical work and reproducible checks, not a session dump.

* 15:49–15:52. While reviewing #2303 we tested the claim that all bit costs are constant on propagation sectors. A move can exchange matched 00 and 11. The two-site heat-trace test failed; a fixed-pair compression following smooth window outcomes instead gave a quadratic energy cost. Checked 87,296 words, then posted the construction in #2358 at 15:51:50.
* 18:57:21. The maintainer confirmed the two-by-two test and invited a separate solution, explicitly leaving verification of the repair to further review.
* 18:58–19:00. Reopened the card, original proof and review. Checked existing issues and credits. The registered Lean problem is the unrestricted exponent, beyond this manuscript. Reworked the entropy estimate: bounding both marginal entropies before averaging makes the branch entropies cancel. This changes the record cost in our review from four log-cardinalities to two. Chose explicit constants for each term.

* 19:01–19:02. Checked the scalar path comparison in every sector including frozen terminal intervals, L=1, boundary hops, and the distinction between a branch support and a product compression. Finished proof.md. Repeated the original exhaustive local test with python3 -IB windows.py.
* 19:03–19:04. Tested 16 coupled path instances and five window lengths with python3 -IB finite.py. Tested all four pair compressions and a nonunitary negative control with python3 -IB bond.py. Outputs are in results/. The PDF was generated with Pandoc and pdfLaTeX using mathptmx (the default lmodern package was unavailable).
* 19:05. Checked the stated constants, scaling, source links, both names, and scope. The original challenge asks about a general exponent and is outside the claim here. No full Lean submission. The public Hugging Face checker URL returned HTTP 401. The selected [activity record](trace/actions.jsonl) contains project-specific events and no personal session data.
