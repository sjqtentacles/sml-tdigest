# sml-tdigest

[![CI](https://github.com/sjqtentacles/sml-tdigest/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-tdigest/actions/workflows/ci.yml)

A t-digest for approximate quantile estimation over a stream of reals, in
pure Standard ML.

**This is a simplified "merging digest" variant, not the full
asymptotically-optimal t-digest** from Ted Dunning's paper "Computing
Extremely Accurate Quantiles Using t-Digests" (or the reference
[`tdunning/t-digest`](https://github.com/tdunning/t-digest) implementation).
The full algorithm drives centroid merging with a scale function `k(q)` that
packs many small centroids near the tails and few large centroids near the
median, giving disproportionately better accuracy at extreme quantiles
(p99, p999). This library instead keeps a plain list of `(mean, weight)`
centroids sorted by mean and, whenever the count exceeds a fixed
`compression` bound, repeatedly merges the adjacent pair of centroids with
the smallest gap between means (weighted-averaging the mean, summing the
weight) until back at the bound. It is reasonably accurate for interior
quantiles of evenly spread data. Merging puts **no limit on a centroid's
weight**, though: when the data is much denser in one region than in another,
a single centroid can absorb most of the samples, and interior quantiles --
the median included -- can be far off. It also does **not** carry the paper's
extra accuracy guarantee at extreme quantiles. Reach for a full implementation
if your data is heavily skewed or you need rigorous p99/p999 accuracy.

`quantile` always returns exactly the true minimum ever added at `p = 0.0`
and exactly the true maximum ever added at `p = 1.0` (both are tracked as
separate anchors, independent of the centroids), and linearly interpolates
between centroid midpoints for `p` in between.

No dependencies, no FFI, no threads, no clock, no randomness: identical
inputs always produce identical output under **MLton** and **Poly/ML**.

## API

```sml
signature TDIGEST =
sig
  type t

  val empty : t                (* default compression (max centroids) = 100 *)
  val make  : int -> t         (* custom compression; raises Subscript if < 1 *)

  val add         : t -> real -> t              (* weight 1.0 *)
  val addWeighted : t -> real -> real -> t       (* value, weight >= 0.0 *)
                         (* both raise Fail on a NaN or infinite argument *)

  val quantile : t -> real -> real  (* p in [0.0,1.0]; raises Fail otherwise or if empty *)
  val median   : t -> real          (* = quantile t 0.5 *)

  val count       : t -> real   (* total weight added *)
  val size        : t -> int    (* centroids currently retained *)
  val compression : t -> int    (* max-centroid-count bound *)
end
```

## Example

```sml
val d = List.foldl (fn (x, t) => Tdigest.add t x) Tdigest.empty
                    (List.tabulate (101, fn i => real i))   (* 0.0 .. 100.0 *)
val 0.0   = Tdigest.quantile d 0.0     (* exact true min *)
val 100.0 = Tdigest.quantile d 1.0     (* exact true max *)
val 50.0  = Tdigest.median d           (* matches the true median exactly here *)
```

Running [`examples/demo.sml`](examples/demo.sml) with `make example` prints:

```
t-digest over 0.0 .. 100.0 (101 points, default compression 100):
  count      = 101.0000
  centroids  = 100
  quantile 0.0000 = 0.0000
  quantile 0.2500 = 24.7500
  quantile 0.5000 = 50.0000
  quantile 0.7500 = 75.2500
  quantile 1.0000 = 100.0000

heavily-compressed digest over 0.0 .. 499.0 (compression = 20):
  count      = 500.0000
  centroids  = 20 (bound = 20)
  quantile 0.0000 = 0.0000
  quantile 0.5000 = 249.5000
  quantile 1.0000 = 499.0000
```

## Accuracy

Two properties the test suite checks against a true reference computed by
hand from fully-known, sorted plain lists (never a third-party numeric
vector):

- **Exact boundaries**: `quantile t 0.0` and `quantile t 1.0` always equal
  the true min/max ever added, exactly, regardless of compression -- shown
  above holding even under 20:1 compression (500 points into 20 centroids).
- **Interior accuracy**: over `0.0 .. 100.0` (101 points, default
  compression 100, one merge triggered), `quantile 0.5`, `quantile 0.25`,
  and `quantile 0.75` are checked within +/-5 of the true 50.0/25.0/75.0 --
  in practice this simplified digest lands exactly on 50.0 for the median in
  that dataset. A second, deliberately over-compressed digest (500 points
  into only 20 centroids) is checked within a looser +/-30 tolerance on the
  median, and its centroid count is checked to never exceed the compression
  bound.
- Quantile output is also checked for monotonicity across `p`.

Because this is the simplified merge-on-overflow variant (not the full
scale-function digest), do not rely on it for accurate extreme-quantile
(p99/p999) estimation with heavy compression, or for any quantile of heavily
skewed data -- interior quantiles of evenly spread data with modest
compression are where it is accurate.

## Build & test

Requires [MLton](http://mlton.org/) and/or [Poly/ML](https://polyml.org/).

```sh
make test        # build + run the suite under MLton
make test-poly   # run the suite under Poly/ML
make all-tests   # both
make example     # build + run the demo
make clean
```

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-tdigest
smlpkg sync
```

Reference `lib/github.com/sjqtentacles/sml-tdigest/tdigest.mlb` from your own
`.mlb` (MLton / MLKit), or feed `sources.mlb` to `tools/polybuild` (Poly/ML).

## Layout

```
sml.pkg                                       smlpkg manifest
Makefile                                      MLton + Poly/ML targets
.github/workflows/ci.yml                      CI: MLton + Poly/ML
lib/github.com/sjqtentacles/sml-tdigest/
  tdigest.sig    TDIGEST signature (documents the simplified-variant scope)
  tdigest.sml    merging-digest implementation
  sources.mlb    ordered source list
  tdigest.mlb    public basis
examples/
  demo.sml       default-compression and heavily-compressed digest walkthrough
test/
  harness.sml    shared assertion harness
  test.sml       structural, accuracy, and compression-bound vectors (48 checks)
  entry.sml / main.sml
tools/polybuild  Poly/ML build wrapper
```

## Tests

48 deterministic checks: a digest of one repeated value returns that value
exactly at every quantile (including the median); an empty digest has
count/size 0 and raises on `quantile`; a digest over `0.0 .. 100.0` (101
points) matches the true min/max exactly and the true median/p25/p75 within
+/-5, plus monotonicity of `quantile` across `p`; `addWeighted` weight
handling (including the weight-0 no-op and negative-weight rejection);
`quantile`/`make` domain-error checks; rejection of NaN and infinite input;
merged means and quantiles staying inside the true min/max; and a heavily-compressed digest (500
points into 20 centroids) whose size never exceeds its bound while still
matching true min/max exactly and the median within +/-30. Run
`make all-tests` to verify identical output under both compilers.

## License

MIT. See [LICENSE](LICENSE).
