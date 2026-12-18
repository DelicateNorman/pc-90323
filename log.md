# PC-90323 | 18 December 2026 UTC

- 15:49–15:50. Proposal #2937 is the only submission located. Zhu–Chen–Hayashi Eq. (37) already determines the regularized two-party REE of the W reduction, so the proposed interval for the marginal-balance ceiling actually collapses to the stated upper endpoint. Gu–Wang–Qiu S6.3 Theorem S1 includes fixed error. Aim for a finite exponential overlap bound for all separable channels.

- 15:51. Consider the unnormalized phase expansion of W, weighted on one output by the square root of its marginal. Two factors use Cauchy, the other uses a uniform phase bound. Initial singular-value truncation loses a growing factor across sectors. An inverse-square-root filter on one party would suppress it; cleaner to interpolate the branch overlap between a trace-norm bound at the weighted end and the physical output norm at the other end.

- 15:52. With branch A X and target matrix W define L = W X*. The strip endpoints are ||sqrt(sigma) L||_1 and ||invsqrt(sigma) L A*||_F ||A||_F. At the midpoint recover the square of the required branch amplitude by the three-lines lemma. Test the first endpoint on contractions. Fourier expansion of a uniform modular sum support and tr sigma = 1 enable phase averaging. Cauchy across Kraus branches gives a finite bound for arbitrary pure inputs, and for unequal Bell dimensions D1,D2,D3 the result specializes to sqrt(D1 D2 D3 / 3^m). Pure nonflat links can be split coherently by Schmidt types with polynomial overhead for a Gaussian converse.

- 15:53–15:55. Wrote the matrix proof using adjoints and a transpose in the vectorization convention. Checked support powers at zero and width-one strip normalization. Derived the dimension product and product norm on unequal maximally entangled edges. Kept the decomposition into empirical counts coherent for nonuniform links. Verified the finite type overhead in amplitude rather than squared overlap.

- 15:55–15:56. Ran the five calibration suites, then check.py and verify.py --check-json. The square root in (1) cannot simply be dropped: a product input suffices for overlap 4/9 with one W, exceeding 1/3. Found the four-term XOR equality test, and a forbidden coordinate from replacing cube roots with signs. Checked singular strip edges, trace preservation, Fourier moments, nonflat type masses and compared channel and vector contractions independently.

- 15:57. Found an extension of the literature point: at R=3/log 3 the entire two-sided profile test passes for every t by the slope and secant bounds of S4.1, not only the t=0 test. Use monotonicity of [1-t]+ - R e(t/R) on both sides of t=1.

- 15:58. Rechecked the sign in Eq. (5) of [3], the product coordinates in (3) of the paper and the chord inequality at R=3/log₂3. Verified the strict endpoint by 3^5 < 2^8 as well as 1003 sampled budgets. The rate checker says “improves ceiling? False”, as expected; its consistency verdict does not test the finite fidelity theorem. Supplementary DataCite queries timed out; OpenAlex returned HTTP 429. No exhaustive priority claim. The primary sources were read directly.

[Paper](proof.pdf) · [Checks](check_output.txt) · [Candidate](certificate_output.txt) · [Selected UTC technical events](trace/actions.jsonl) · [Commands](README.md)
