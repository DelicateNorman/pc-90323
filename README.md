# PC-90323 | A finite fidelity bound for preparing W states from a Bell triangle

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2937) · [Paper](proof.pdf) · [Proof and sources](submission/proof.md) · [Diagnostics](check_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, independent checks, code and writing.

**Partial result.** For any trace-preserving separable channel, thus also any LOCC protocol, the overlap with m W targets from n Bell triangles satisfies

$$
 F\le \sqrt{8^n/3^m}.
$$

This gives an exponential converse above 3/log₂3. It does not lower the asymptotic ceiling. The method combines a strip interpolation inequality on each Kraus branch with an average over independent cube roots of unity. The paper also treats unequal maximally entangled links, pure links with nonuniform spectra, and uniform modular-sum targets. Section 7 shows why the entire cited two-sided profile test on the given conversion yields the same ceiling as its zero-budget case.

## Reproduction

Use Python 3.12.3 with NumPy 2.5.5, and SciPy 1.18.1 for the original [proposal checks](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/bell-triangle-to-w-distillation-rate/verify.py). To rebuild the PDF use Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -IB submission/check.py
python3 -IB /path/to/verify.py
python3 -IB /path/to/verify.py --check-json submission/rate.json
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

This is an expert-review problem. The [rate entry](submission/rate.json) records the upper endpoint to floating-point precision. The [candidate verdict](certificate_output.txt) tests consistency only. The [independent diagnostics](submission/check.py) cover singular matrices, unequal dimensions, direct contractions, positive and negative controls, information tails and profile bounds. They are not premises of the proof.

[Selected events](trace/actions.jsonl) contain UTC timestamps, edited descriptions, technical drafts, search excerpts and checks. Empty output means no retained text. Private information and unrelated work are omitted. The paper supersedes drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
