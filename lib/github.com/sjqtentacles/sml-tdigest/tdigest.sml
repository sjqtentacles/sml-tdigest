(* tdigest.sml - simplified "merging digest" t-digest.

   See the header comment in tdigest.sig for exactly what is (and is not)
   implemented: this is a plain-list merging digest, not the full
   scale-function-driven algorithm from Dunning's paper.

   Representation: centroids is a list of (mean, weight) pairs sorted
   ascending by mean, always with strictly positive weight. minV/maxV track
   the true minimum/maximum ever added, independent of the centroids, and
   are used as exact anchors for quantile 0.0 / 1.0. *)

structure Tdigest :> TDIGEST =
struct

  type t = { compression : int,
             centroids : (real * real) list,   (* (mean, weight), sorted by mean *)
             total : real,
             minV : real option,
             maxV : real option }

  fun compression ({ compression = c, ... } : t) = c
  fun count ({ total, ... } : t) = total
  fun size ({ centroids, ... } : t) = length centroids

  fun make c =
    if c < 1 then raise Subscript
    else { compression = c, centroids = [], total = 0.0, minV = NONE, maxV = NONE }

  val empty = make 100

  (* insert a new (mean, weight) centroid keeping the list sorted by mean. *)
  fun insert (c, []) = [c]
    | insert (c as (m, _), (c2 as (m2, _)) :: rest) =
        if m <= m2 then c :: c2 :: rest else c2 :: insert (c, rest)

  (* gaps between consecutive centroid means. *)
  fun gaps [] = []
    | gaps [_] = []
    | gaps ((m1, _) :: (rest as (m2, _) :: _)) = Real.abs (m2 - m1) :: gaps rest

  (* index (0-based) of the smallest gap; ties resolve to the earliest. *)
  fun argminIndex (d0 :: ds) =
        let
          fun go (_, best, _, []) = best
            | go (i, best, bestV, d :: rest) =
                if d < bestV then go (i + 1, i, d, rest) else go (i + 1, best, bestV, rest)
        in go (1, 0, d0, ds) end
    | argminIndex [] = raise Fail "Tdigest: argminIndex on empty gap list"

  (* v limited to [lo, hi]. *)
  fun clamp (lo, hi, v) = if v < lo then lo else if v > hi then hi else v

  (* merge the centroid at index idx with the one immediately after it,
     weighted-averaging the mean and summing the weight. The weights are
     scaled first so that no product overflows, and rounding is kept from
     moving the mean outside [m1, m2]. *)
  fun mergeAt (0, (m1, w1) :: (m2, w2) :: rest) =
        let val w = w1 + w2
        in (clamp (m1, m2, m1 * (w1 / w) + m2 * (w2 / w)), w) :: rest end
    | mergeAt (n, c :: cs) = c :: mergeAt (n - 1, cs)
    | mergeAt (_, _) = raise Fail "Tdigest: internal mergeAt index out of range"

  fun compressTo (comp, cs) =
    if length cs <= comp then cs
    else
      case gaps cs of
        [] => cs
      | gs => compressTo (comp, mergeAt (argminIndex gs, cs))

  fun addWeighted (t as { compression = comp, centroids, total, minV, maxV }) v w =
    if not (Real.isFinite v) then raise Fail "Tdigest.addWeighted: value is not finite"
    else if not (Real.isFinite w) then raise Fail "Tdigest.addWeighted: weight is not finite"
    else if w < 0.0 then raise Fail "Tdigest.addWeighted: negative weight"
    else if Real.== (w, 0.0) then t
    else if not (Real.isFinite (total + w)) then
      raise Fail "Tdigest.addWeighted: total weight is not finite"
    else
      let
        val centroids' = compressTo (comp, insert ((v, w), centroids))
        val minV' = SOME (case minV of NONE => v | SOME m => Real.min (m, v))
        val maxV' = SOME (case maxV of NONE => v | SOME m => Real.max (m, v))
      in
        { compression = comp, centroids = centroids', total = total + w,
          minV = minV', maxV = maxV' }
      end

  fun add t v = addWeighted t v 1.0

  (* boundary points (cumulative-rank, value): the true min at rank 0, each
     centroid's mean at its cumulative-weight midpoint, and the true max at
     rank = total weight. Ranks are strictly increasing since every
     centroid has strictly positive weight. *)
  fun boundaryPoints (centroids, total, minv, maxv) =
    let
      fun go (_, []) = []
        | go (cum, (m, w) :: rest) = (cum + w / 2.0, m) :: go (cum + w, rest)
    in (0.0, minv) :: go (0.0, centroids) @ [(total, maxv)] end

  fun interp target ((r0, v0) :: (pts as (r1, v1) :: _)) =
        if target <= r0 then v0
        else if target <= r1 then
          (if Real.== (r1, r0) then v0
           else
             let
               val f = (target - r0) / (r1 - r0)
               val d = v1 - v0
               (* v1 - v0 overflows when the two are huge with opposite signs *)
               val v = if Real.isFinite d then v0 + f * d
                       else v0 * (1.0 - f) + v1 * f
             in clamp (v0, v1, v) end)
        else interp target pts
    | interp _ [ (_, v0) ] = v0
    | interp _ [] = raise Fail "Tdigest.quantile: internal: no boundary points"

  fun quantile ({ centroids, total, minV, maxV, ... } : t) p =
    if Real.isNan p orelse p < 0.0 orelse p > 1.0 then
      raise Fail "Tdigest.quantile: p must be in [0.0, 1.0]"
    else if total <= 0.0 then
      raise Fail "Tdigest.quantile: digest is empty"
    else
      let
        val minv = valOf minV
        val maxv = valOf maxV
        val pts = boundaryPoints (centroids, total, minv, maxv)
      in
        if p <= 0.0 then minv
        else if p >= 1.0 then maxv
        else interp (p * total) pts
      end

  fun median t = quantile t 0.5

end
