# Research record

The [23 timestamped development excerpts](actions.jsonl) include lookups, exploratory calculations, drafting, an incorrect early comparison and its replacement, and independent verification. They omit unrelated work and private session data.

## Scope

We checked the Physics Commons catalogue and searched GitHub, OpenAlex and arXiv for related issues, observations and component models. [Ashton et al.](https://arxiv.org/abs/1907.01124v1) report the observational motivation. [Pizzochero et al.](https://arxiv.org/abs/1910.00066v2) and [Montoli et al.](https://arxiv.org/abs/2005.01594v2) give the linear model with two reservoirs. We pose a question about the largest transient over variable reservoir counts at two fixed rate moments. No exhaustive literature claim is made.

## Checks and changes

1. A small spread about rate two and a rare reservoir at rate one can both affect the peak on the same scale. The observable inertia was selected to balance these terms. Local constrained fits explored systems of three to five reservoirs. Different starting points sometimes missed better configurations even with three rates. None of those computations is used to assert an optimum.
2. A tentative threshold of 3/8 for the two-rate problem failed. Initial lags above the final change need not remain above it. The exact slow residue gives 19/40. A symbolic check evaluates the secular test at variances 3/8, 19/40 and 1/2. The positive test value at 3/8 detects the erroneous earlier threshold.
3. We checked that the small-spread expansion is uniform on the peak scale, including control of the times outside that range. The proof of finite attainment uses variation at a fixed optimal time, compactness of the moment hull and analyticity. The support restriction at small variance additionally uses derivative bounds uniform across the slow and central regions. A separate reading checked the quadratic majorant, the exponential growth test at negative rates and the sharper derivative at the two central contacts.
4. The finite examples enforce the moments by rational identities. They were evaluated by a ball enclosure of uniformization and a separate 250-decimal-digit calculation using the roots of the rational secular equation. Nine damaged inputs fail the constraint or positivity checks. The code certifies positive responses at specific times. The bound on the number of rates at an optimum is analytical.

OpenAI Codex (gpt-6.3-astra high) assisted with derivation, literature checks, code and writing. The two proposers contributed equally.
