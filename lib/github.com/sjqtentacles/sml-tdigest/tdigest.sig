(* tdigest.sig

   t-digest: an approximate quantile sketch over a stream of reals, in pure
   Standard ML.

   This is the MERGING t-digest of Dunning and Ertl, "Computing Extremely
   Accurate Quantiles Using t-Digests". Samples are buffered; when the buffer
   is full it is sorted together with the existing (mean, weight) centroids,
   equal values are joined, and if more than `compression` centroids are left,
   one pass over them merges neighbours as long as the merged centroid spans
   at most 1 unit of the scale function
       k1 (q) = delta / (2 pi) * asin (2 q - 1).
   This limits a merged centroid at quantile q to a share of about
   2 pi / delta * sqrt (q (1 - q)) of the total weight, whatever the
   values look like: small near the tails, largest at the median. delta is
   the first of 2.0, 1.8, 1.6, 1.4, 1.2 and 1.0 times `compression` that
   leaves at most `compression` centroids; the last always does.

   ACCURACY is a matter of RANK, not of value: the estimate for p is close to
   the exact quantile of some p' near p. On skewed data a small rank error can
   still be a large difference in value. A digest of at most
   `compression` distinct values averages nothing. Measured rank errors are in
   the README; they are measurements, not a proven bound. They grow when the
   values span hundreds of orders of magnitude, because the mean of a centroid
   is then close to its largest value, and a compression below about 50 is
   coarse.

   `quantile` always returns exactly the true minimum ever added at p=0.0
   and exactly the true maximum ever added at p=1.0 (both are tracked
   separately as anchors), and linearly interpolates between centroid
   midpoints for p in between. Equal values joined in one centroid count as
   separate samples there, so the estimate is that value over their whole
   range of ranks.

   No dependencies, no FFI, threads, clock, or randomness: identical inputs
   always produce identical output under MLton and Poly/ML. *)

signature TDIGEST =
sig
  type t

  (* an empty digest with the default compression (max centroid count) of
     100, following the common t-digest convention. *)
  val empty : t

  (* make compression: an empty digest that never retains more than
     `compression` centroids (besides a buffer of fewer than 5 * compression
     recent samples). Raises Subscript if compression < 1. *)
  val make : int -> t

  val add         : t -> real -> t              (* weight 1.0 *)
  (* value, weight >= 0.0. Both raise Fail if the value is NaN or infinite;
     addWeighted also if the weight is negative, NaN or infinite, or would
     make the total weight infinite. *)
  val addWeighted : t -> real -> real -> t

  (* quantile t p: estimated value at quantile p, p in [0.0, 1.0].
     Raises Fail if p is outside [0.0, 1.0], NaN, or the digest is empty. *)
  val quantile : t -> real -> real
  val median   : t -> real                       (* = quantile t 0.5 *)

  (* merge (a, b): a digest of everything added to a and to b, with the
     compression of a. Raises Fail if the total weight would be infinite. *)
  val merge : t * t -> t

  val count       : t -> real                    (* total weight added so far *)
  val size        : t -> int                     (* number of centroids, buffered samples merged in *)
  val compression : t -> int                     (* the max-centroid-count this digest enforces *)
end
