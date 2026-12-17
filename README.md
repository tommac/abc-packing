# Cross-polytope packings and exceptional abc triples

**Verification materials for [certXiv.org](https://certxiv.org/)** · Tom Maciejewski

Publication pending.

The paper bounds the asymptotic density of translates of the cross-polytope and uses that estimate to count coprime sums with unusually small radicals. A classical spherical polynomial gives a packing base below 0.69463 and an excess coefficient of 6.7873. A moving-subspace kernel improves these to 0.69442 and 6.7883. A separate weighted estimate gives an alternative between more triples and greater excess.

The script checks finite cases only. The general mathematical arguments are written proofs.

## Replay

Use Python 3.9 or later with only its standard library.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -I -B verify_constants.py
~~~
