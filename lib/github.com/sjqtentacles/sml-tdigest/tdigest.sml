(* tdigest.sml - merging t-digest with the k1 (arcsine) scale function.

   See the header comment in tdigest.sig for the algorithm and its limits.

   Representation: centroids is a list of (mean, weight) pairs sorted
   ascending by mean, at most `compression` of them, each with strictly
   positive weight. buffer holds the nbuf samples added since the last merge
   pass, newest first. minV/maxV track the true minimum/maximum ever added,
   independent of the centroids, and are used as exact anchors for quantile
   0.0 / 1.0. *)

structure Tdigest :> TDIGEST =
struct

  type t = { compression : int,
             centroids : (real * real) list,   (* (mean, weight), sorted by mean *)
             buffer : (real * real) list,      (* (value, weight), unsorted *)
             nbuf : int,
             total : real,
             minV : real option,
             maxV : real option }

  fun compression ({ compression = c, ... } : t) = c
  fun count ({ total, ... } : t) = total

  fun make c =
    if c < 1 then raise Subscript
    else { compression = c, centroids = [], buffer = [], nbuf = 0,
           total = 0.0, minV = NONE, maxV = NONE }

  val empty = make 100

  (* v limited to [lo, hi]. *)
  fun clamp (lo, hi, v) = if v < lo then lo else if v > hi then hi else v

  (* ---- sorting by mean: a stable bottom-up merge sort ---- *)

  fun mergeSorted (xs, ys) =
    let
      fun go ([], ys, acc) = List.revAppend (acc, ys)
        | go (xs, [], acc) = List.revAppend (acc, xs)
        | go (xs as (x as (mx : real, _ : real)) :: xt,
              ys as (y as (my : real, _ : real)) :: yt, acc) =
            if mx <= my then go (xt, ys, x :: acc) else go (xs, yt, y :: acc)
    in go (xs, ys, []) end

  fun sort cs =
    let
      fun pairs (a :: b :: rest, acc) = pairs (rest, mergeSorted (a, b) :: acc)
        | pairs ([a], acc) = rev (a :: acc)
        | pairs ([], acc) = rev acc
      fun loop [] = []
        | loop [run] = run
        | loop runs = loop (pairs (runs, []))
    in loop (List.map (fn c => [c]) cs) end

  (* ---- the merge pass ---- *)

  (* The k1 scale function is k(q) = delta / (2 pi) * asin (2q - 1), and a
     centroid covering quantiles qL .. qR may be a merged one only if
     k(qR) - k(qL) <= 1. Put q at the point (q, sqrt (q (1 - q))) of a circle
     of diameter 1: k is then proportional to the arc length, and the rule
     says that the chord from qL to qR is at most sin (pi / delta). Testing
     the squared chord needs only sqrt, which IEEE 754 rounds exactly.

     Size bound: the pass is greedy, so two neighbours together always span
     more than 1 in k, while k spans delta / 2 in all. Hence there are fewer
     than delta / 2 disjoint neighbour pairs, and at most delta centroids.
     The factor just above 1 keeps rounding from breaking that argument. *)
  fun chordLimit delta =
    if delta <= 2 then 2.0     (* everything fits in one centroid *)
    else let val s = Math.sin (Math.pi / real delta) in s * s * 1.000000001 end

  fun point (cum, total) =
    let val q = Real.min (cum / total, 1.0)
    in (q, Math.sqrt (q * (1.0 - q))) end

  (* one greedy pass over centroids sorted by mean. The weights are scaled before multiplying so that
     no product overflows, and the merged mean is kept between its inputs. *)
  fun pass (_, []) = []
    | pass (delta, (m0, w0) :: rest) =
        let
          val limit = chordLimit delta
          val total = List.foldl (fn ((_, w), s) => s + w) w0 rest
          (* (qL, sL): point where the open centroid (m, w) starts;
             cum: weight before it. *)
          fun go ([], _, _, m, w, acc) = rev ((m, w) :: acc)
            | go ((m', w') :: cs, (qL, sL), cum, m, w, acc) =
                let
                  val w2 = w + w'
                  val (qR, sR) = point (cum + w2, total)
                  val dq = qR - qL
                  val ds = sR - sL
                in
                  if dq * dq + ds * ds <= limit then
                    go (cs, (qL, sL), cum,
                        clamp (m, m', m * (w / w2) + m' * (w' / w2)), w2, acc)
                  else
                    go (cs, point (cum + w, total), cum + w, m', w', (m, w) :: acc)
                end
        in go (rest, (0.0, 0.0), 0.0, m0, w0, []) end

  (* fold the buffer into the centroids. Nothing is merged while everything
     fits, so a digest of at most `compression` samples is lossless.
     Among equal values the newest comes first. *)
  fun flush (t as { compression = comp, centroids, buffer, nbuf, total,
                    minV, maxV } : t) : t =
    if nbuf = 0 then t
    else
      let
        val cs = mergeSorted (sort buffer, centroids)
        val centroids' = if length cs <= comp then cs else pass (comp, cs)
      in
        { compression = comp, centroids = centroids', buffer = [], nbuf = 0,
          total = total, minV = minV, maxV = maxV }
      end

  (* run a pass once the buffer is worth sorting: five times the compression,
     as in the reference implementation (and no product to overflow). *)
  fun flushIfFull (t as { compression = comp, nbuf, ... } : t) =
    if nbuf div 5 >= comp then flush t else t

  fun size t = length (#centroids (flush t))

  fun optBy _ (NONE, b) = b
    | optBy _ (a, NONE) = a
    | optBy f (SOME a, SOME b) = SOME (f (a, b))

  fun addWeighted (t as { compression = comp, centroids, buffer, nbuf, total,
                          minV, maxV } : t) v w =
    if not (Real.isFinite v) then raise Fail "Tdigest.addWeighted: value is not finite"
    else if not (Real.isFinite w) then raise Fail "Tdigest.addWeighted: weight is not finite"
    else if w < 0.0 then raise Fail "Tdigest.addWeighted: negative weight"
    else if Real.== (w, 0.0) then t
    else if not (Real.isFinite (total + w)) then
      raise Fail "Tdigest.addWeighted: total weight is not finite"
    else
      flushIfFull
        { compression = comp, centroids = centroids, buffer = (v, w) :: buffer,
          nbuf = nbuf + 1, total = total + w,
          minV = optBy Real.min (minV, SOME v), maxV = optBy Real.max (maxV, SOME v) }

  fun add t v = addWeighted t v 1.0

  fun merge (a : t, b : t) : t =
    if #total b <= 0.0 then a
    else if not (Real.isFinite (#total a + #total b)) then
      raise Fail "Tdigest.merge: total weight is not finite"
    else
      flushIfFull
        { compression = #compression a, centroids = #centroids a,
          buffer = #buffer b @ #centroids b @ #buffer a,
          nbuf = #nbuf a + #nbuf b + length (#centroids b),
          total = #total a + #total b,
          minV = optBy Real.min (#minV a, #minV b),
          maxV = optBy Real.max (#maxV a, #maxV b) }

  (* boundary points (cumulative-rank, value): the true min at rank 0, each
     centroid's mean at its cumulative-weight midpoint, and the true max at
     rank = total weight. Ranks are strictly increasing since every
     centroid has strictly positive weight. *)
  fun boundaryPoints (centroids, total, minv, maxv) =
    let
      fun go (_, [], acc) = List.revAppend (acc, [(total, maxv)])
        | go (cum, (m, w) :: rest, acc) =
            go (cum + w, rest, (cum + w / 2.0, m) :: acc)
    in go (0.0, centroids, [(0.0, minv)]) end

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

  fun quantile (t as { total, minV, maxV, ... } : t) p =
    if Real.isNan p orelse p < 0.0 orelse p > 1.0 then
      raise Fail "Tdigest.quantile: p must be in [0.0, 1.0]"
    else if total <= 0.0 then
      raise Fail "Tdigest.quantile: digest is empty"
    else
      let
        val minv = valOf minV
        val maxv = valOf maxV
        val pts = boundaryPoints (#centroids (flush t), total, minv, maxv)
      in
        if p <= 0.0 then minv
        else if p >= 1.0 then maxv
        else interp (p * total) pts
      end

  fun median t = quantile t 0.5

end
