# Cross-polytope packings and exceptional abc triples

**[Published in certXiv.org](https://certxiv.org/abs/certxiv:2612.00193v1)** · certxiv:2612.00193v1 · 2026-12-27

Tom Maciejewski · [Linked PDF](article.pdf) · [LaTeX source](article.tex) · [Original verification snapshot](https://github.com/tommac/abc-packing/tree/f4044aff414f5835a5d81e14e2756e6baee0df9b)

certXiv reports TCB-2 for the article. The TCB-2 replay checked finite computations at the linked commit. The general theorems rely on the written proofs.

The paper bounds the asymptotic density of translates of the cross-polytope and uses that estimate to count coprime sums with unusually small radicals. A classical spherical polynomial gives a packing base below 0.69463 and an excess coefficient of 6.7873. A moving-subspace kernel improves these to 0.69442 and 6.7883. A separate weighted estimate gives an alternative between more triples and greater excess.

The script checks finite cases only. The general mathematical arguments are written proofs.

## Replay

Use Python 3.9 or later with only its standard library.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -I -B verify_constants.py
~~~

## Suggested citation

Tom Maciejewski. “[Cross-polytope packings and exceptional abc triples](https://certxiv.org/abs/certxiv:2612.00193v1).” *certXiv*, 2026, certxiv:2612.00193v1. [BibTeX](citation.bib)

The distribution PDF adds a clickable edition link on page one. The archived edition at certXiv preserves the original submission. The mathematical text is identical.
