# Hexagon Submission Metadata (Copy-Paste Ready)

- **Title:** Adjacent Pairs in the Binomial Moment Problem: Order, Collisions, and Sharp Spread for Optimal Supports of k-Wise Independent Bits
- **Author:** Tuomas Peronvuo
- **Email:** tuomas.peronvuo@gmail.com
- **ORCID:** 0009-0003-1626-3614
- **Primary Category:** math.PR (Probability)
- **Secondary Category:** math.CO (Combinatorics)
- **MSC 2020:** 60E15, 44A60 (Primary); 05A10, 60C05, 90C05 (Secondary)
- **Recommended License:** CC BY 4.0 (or Hexagon perpetual non-exclusive license)
- **Upload File:** `Prism_Adjacent_Pairs_Hexagon_Upload.zip` (pdfLaTeX source only; no code)

## Technical Abstract
For the maximum probability that n Bernoulli variables of common parameter p are all one under k-wise independence, the even-order linear program has optimal bases formed from adjacent integer pairs together with the distinguished node n. We show that, as p increases, every active pair moves weakly to the right: at each interior breakpoint, precisely the pairs with vanishing lower weights advance by one lattice step, without collisions. The key ingredient is a strict exponential interpolation inequality applied to the complement of the support. A second argument using a convex density ratio establishes monotonicity of the largest attainable spread in n, proves the exact fourth-order spread formula Msp(n,4) = floor(sqrt(n-2)) + 2 for all n >= 6, and identifies the sharp leading constant xi_s at every fixed even order k = 2s >= 4 as the largest root of the monic probabilists' Hermite polynomial He_s. We also establish an algebraic-degree bound for exceptional simultaneous breakpoints (settling rationality for k = 4 and k = 6), give an exact arithmetic characterization of all order-four exceptions, and determine the asymptotic correlation between active interval lengths and spreads. These results settle Conjectures 5.2, 5.4, 5.5, 5.9 (for k = 4, 6), 5.10, 5.12, and 5.13, as well as the spread-growth and correlation questions of Berend, Ernst, Kontorovich, and Kumar (2026).

## Layman Summary
Imagine n biased coins, each landing heads with probability p, where any small group of k coins behaves independently. We prove that the worst-case probability of all n coins landing heads is governed by adjacent pairs of head counts that slide smoothly to the right one step at a time without ever colliding, bounding the total number of active configurations by 1 + k(n-k)/2. We also prove the exact fourth-order maximum spread floor(sqrt(n-2)) + 2 and show that for general even k = 2s the maximum spread grows like xi_s * sqrt(n-1), where xi_s is the largest root of the s-th Hermite polynomial.

## AI Provenance Declaration (for Hexagon Form)
- **AI Tools Used:** OpenAI ChatGPT Astra 6.3
- **Origin / Role:** AI-assisted mathematical derivation, proof structuring, verification scripting, and manuscript drafting.
- **Human Responsibility:** Reviewed and verified by the human author (Tuomas Peronvuo, ORCID 0009-0003-1626-3614), with independent exact-arithmetic verification across 343,739 candidate supports and 14,436 transitions (0 violations).
- **Comments:** Preprint for independent specialist review. Complete reproducible verification code and CSV tables are archived separately on Zenodo/GitHub (not included in the Hexagon LaTeX upload per Hexagon guidelines).
