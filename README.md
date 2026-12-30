# sml-tdigest

[![CI](https://github.com/sjqtentacles/sml-tdigest/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-tdigest/actions/workflows/ci.yml)

A t-digest for approximate quantile estimation over a stream of reals, in
pure Standard ML.

This is the **merging t-digest** of Ted Dunning and Otmar Ertl, "Computing
Extremely Accurate Quantiles Using t-Digests", with the `k1` (arcsine) scale
function. Samples are buffered; when the buffer is full it is sorted together
with the existing `(mean, weight)` centroids, and equal values are joined. If
more than `compression` centroids are left, one pass merges neighbours as long
as the merged centroid spans at most one unit of
`k1(q) = delta / (2 pi) * asin(2q - 1)`. That limits a merged centroid at
quantile `q` to a share of about `2 pi / delta * sqrt(q (1 - q))` of the total
weight, whatever the values look like: centroids are small near the tails and
largest at the median. `delta` starts at twice the compression and is lowered,
at most to the compression itself, until no more than `compression` centroids
are left.

`quantile` always returns exactly the true minimum ever added at `p = 0.0`
and exactly the true maximum ever added at `p = 1.0` (both are tracked as
separate anchors, independent of the centroids), and linearly interpolates
between centroid midpoints for `p` in between. A value frequent enough to keep
a centroid of its own is returned over the whole range of ranks it occupies.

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

  val merge : t * t -> t     (* everything added to either; compression of the first *)

  val count       : t -> real   (* total weight added *)
  val size        : t -> int    (* centroids, buffered samples merged in *)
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
  centroids  = 77
  quantile 0.0000 = 0.0000
  quantile 0.2500 = 24.7500
  quantile 0.5000 = 50.0000
  quantile 0.7500 = 75.2500
  quantile 1.0000 = 100.0000

heavily-compressed digest over 0.0 .. 499.0 (compression = 20):
  count      = 500.0000
  centroids  = 18 (bound = 20)
  quantile 0.0000 = 0.0000
  quantile 0.5000 = 249.5000
  quantile 1.0000 = 499.0000
```

## Accuracy

- **Exact boundaries**: `quantile t 0.0` and `quantile t 1.0` always equal
  the true min/max ever added, regardless of compression.
- **Few distinct values**: up to `compression` distinct values, no two
  different values are averaged, so every quantile is interpolated from the
  samples themselves, however often each value occurs.
- **Other inputs**: the error is a matter of *rank*, not of value. The rank
  error of an estimate `x` for `p` is the distance from `p` to the share of
  samples below (or at) `x`; 0.01 means that `x` is an exact quantile for some
  `p'` within 0.01 of `p`. On skewed data a small rank error can still be a
  large difference in value.

Largest rank error measured against the exact sorted data, over
`p = 0.001, 0.002, ..., 0.999`, for one digest and for merged digests (20
interleaved parts, 20 consecutive parts, and a binary tree of 64 parts). The
worst case is shown:

| Data | compression 50 | 100 (default) | 200 | 1000 |
|------|---------------:|--------------:|----:|-----:|
| uniform, normal, exponential, log-normal (sigma 3), Pareto (alpha 0.5); uniform and log-normal also sorted and reversed | 0.013 | 0.008 | 0.003 | 0.001 |
| 2000 values growing up to `1.0001^(i^2/10)` (17 orders of magnitude) and `2000/(2000-i)` | 0.016 | 0.005 | 0.002 | 0 |
| duplicate-heavy: 10 distinct values; 90% zeros | 0.008 | 0.004 | 0.002 | 0.001 |

With the default compression the error was at most 0.002 at p01/p99 and 0.001
at p001/p999 on all of these. Apart from the 2000-value sets, sample sizes
were 10,000 and 100,000 (also 1,000 at compression 100, only 100,000 at 1000),
from a seeded generator. These are measurements, not a proven bound.

Two limits to know about. When the values span hundreds of orders of magnitude,
the mean of a centroid is close to its largest value and the error grows: 5,000
values `+-10^e` with `e` uniform in -300 .. 308 gave 0.29 at compression 50,
0.08 at 100, 0.03 at 200 and 0.002 at 1000. And a very small compression is
coarse: at 20 the three rows were 0.029, 0.098 and 0.018 (10,000 samples).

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
  tdigest.sig    TDIGEST signature (algorithm and accuracy notes)
  tdigest.sml    merging t-digest, k1 scale function
  sources.mlb    ordered source list
  tdigest.mlb    public basis
examples/
  demo.sml       default-compression and heavily-compressed digest walkthrough
test/
  harness.sml    shared assertion harness
  test.sml       structural, accuracy, and compression-bound vectors (120 checks)
  entry.sml / main.sml
tools/polybuild  Poly/ML build wrapper
```

## Tests

120 deterministic checks: a digest of one repeated value returns that value
exactly at every quantile (including the median); an empty digest has
count/size 0 and raises on `quantile`; a digest over `0.0 .. 100.0` (101
points) matches the true min/max exactly and the true median/p25/p75 within
+/-5, plus monotonicity of `quantile` across `p`; `addWeighted` weight
handling (including the weight-0 no-op and negative-weight rejection);
`quantile`/`make` domain-error checks; rejection of NaN and infinite input;
merged means and quantiles staying inside the true min/max; the rank error and
size of one digest and of ten merged digests on thirteen datasets (smooth,
heavy-tailed, sorted, reversed and duplicate-heavy); exact quantiles of a few
values repeated many times; and a heavily-compressed digest (500
points into 20 centroids) whose size never exceeds its bound while still
matching true min/max exactly and the median within +/-30. Run
`make all-tests` to verify identical output under both compilers.

## License

MIT. See [LICENSE](LICENSE).
