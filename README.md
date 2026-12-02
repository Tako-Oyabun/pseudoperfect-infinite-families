# Eight Infinite Families of Strongly Pseudoperfect Numbers That Are Not Extremely Strongly Pseudoperfect

Angelo Mellino (Belgium), 2 December 2026.

This repository is prepared as the computational supplement to the manuscript named above. It contains the verification programs, exact certificates, and execution records; the manuscript is distributed separately. No publication or peer-review status is asserted here.

## Contents and reproduction

- `original_verification/`: two Python 3 standard-library verification implementations, with regenerated certificates and logs.
- `supplementary_verification/`: a separate Python implementation generated with Claude assistance without access to the original code, and results regenerated in the editorial environment. Requires Python 3 and NumPy; tested on Python 3.13.5 and NumPy 2.3.5. Run the supplementary verification sequentially. The direct meet-in-the-middle computations may require several GiB of RAM; do not launch multiple instances simultaneously. Use a disposable working copy for regeneration.

- `additional_verification/`: a depth-first enumeration using the Python standard library, with its exact certificates and execution log. It was generated with ChatGPT assistance in a separate computational cross-check.

Verify the archive before changing any files: `sha256sum -c SHA256SUMS.txt`.

Original checks:

```sh
cd original_verification
python3 verify.py > verification.txt
python3 crosscheck.py > crosscheck.txt
cd ..
```

Supplementary checks:

```sh
sh supplementary_verification/code/run_all.sh supplementary_verification/results
```

Additional depth-first check (run after the preceding checks):

```sh
python3 additional_verification/independent_check.py
```

This check reproduced all eight finite certificates, tested the explicit constructions for k = 1 through 43 in each family, and verified the cross-divisibility conditions for the distinct family primes. Its exponent range overlaps the earlier checks and must not be added to them as a count of distinct constructions. The original CSV and both original logs reproduced byte-for-byte. The supplementary certificate CSV, explicit-construction CSV and search-space JSON reproduced byte-for-byte; the other two JSON files reproduced after ignoring execution-time fields. Timing and software version entries in logs are environment-dependent. The programs use exact integer arithmetic. The original bitset count saturates at two, so the observed zero and one are exact. The supplementary code uses bounded NumPy integer arithmetic with overflow checks.

The verification checks eight finite certificates, direct counts for k=1,2 in all families and k=3 in F1,F2, 344 explicit constructions (including the original 56), and 3,600 small cases within the hypotheses (1 <= m <= 200, p prime, p <= sigma(m), p not dividing m, k >= 1, and m*p^k <= 400000). Direct counts at k=3 in F3–F8 are not performed. The finite computations are not extrapolated to arbitrary exponents: the all-exponent conclusion uses the mathematical carry reduction and the finite certificates. Tests outside the hypotheses are diagnostic only.

The original verification and additional depth-first check were developed with ChatGPT assistance; the separate implementation was developed with Claude assistance. No independent human mathematical review has been established. No claim of priority is made.

## Licensing

Verification software (`.py` and `.sh` files) is distributed under the MIT license (see `LICENSE-MIT.txt`). Documentation, certificates, and execution records are distributed under CC BY 4.0 (see `LICENSE-DATA.txt`). No rights in third-party dependencies are granted by these licenses.

Author ORCID: https://orcid.org/0009-0009-3974-8626.

