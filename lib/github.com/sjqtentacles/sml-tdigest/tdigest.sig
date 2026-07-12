(* tdigest.sig

   t-digest: an approximate quantile sketch over a stream of reals, in pure
   Standard ML.

   IMPLEMENTATION NOTE: this is a SIMPLIFIED "merging digest" variant, not
   the full asymptotically-optimal t-digest of Dunning's paper "Computing
   Extremely Accurate Quantiles Using t-Digests". The full algorithm drives
   centroid merging with a scale function `k(q)` that packs many small
   centroids near the tails (q near 0 or 1) and few large centroids near the
   median, giving disproportionately better accuracy at extreme quantiles
   (p99, p999). This variant instead keeps a plain list of (mean, weight)
   centroids sorted by mean and, whenever the count exceeds a fixed
   `compression` bound, repeatedly merges the adjacent pair of centroids
   with the smallest gap between means (weighted-averaging mean and summing
   weight) until back at the bound. It is correct and reasonably accurate
   for interior quantiles (the property this library's tests check), but
   does NOT have the paper's extra accuracy guarantee at extreme quantiles.
   Users needing rigorous p99/p999 accuracy should reach for a full
   implementation instead.

   `quantile` always returns exactly the true minimum ever added at p=0.0
   and exactly the true maximum ever added at p=1.0 (both are tracked
   separately as anchors), and linearly interpolates between centroid
   midpoints for p in between.

   No dependencies, no FFI, threads, clock, or randomness: identical inputs
   always produce identical output under MLton and Poly/ML. *)

signature TDIGEST =
sig
  type t

  (* an empty digest with the default compression (max centroid count) of
     100, following the common t-digest convention. *)
  val empty : t

  (* make compression: an empty digest that never retains more than
     `compression` centroids. Raises Subscript if compression < 1. *)
  val make : int -> t

  val add         : t -> real -> t              (* weight 1.0 *)
  val addWeighted : t -> real -> real -> t       (* value, weight >= 0.0; raises Fail if weight < 0.0 *)

  (* quantile t p: estimated value at quantile p, p in [0.0, 1.0].
     Raises Fail if p is outside [0.0, 1.0], NaN, or the digest is empty. *)
  val quantile : t -> real -> real
  val median   : t -> real                       (* = quantile t 0.5 *)

  val count       : t -> real                    (* total weight added so far *)
  val size        : t -> int                     (* number of centroids currently retained *)
  val compression : t -> int                     (* the max-centroid-count this digest enforces *)
end
