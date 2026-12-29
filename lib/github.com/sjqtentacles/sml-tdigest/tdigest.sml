(* tdigest.sml - merging t-digest with the k1 (arcsine) scale function.

   See the header comment in tdigest.sig for the algorithm and its limits.

   Representation: centroids is a list of (mean, weight, first, last) sorted
   ascending by mean, at most `compression` of them, each with strictly
   positive weight. The estimate is flat at the mean from rank `first` after
   the start of the centroid to rank `last` before its end. Both are half the
   weight (one point, the midpoint) except in a centroid made of equal values,
   where they are half the weight of its first and of its last sample. buffer
   holds the nbuf samples added since the last merge pass, newest first. minV/maxV track the true minimum/maximum ever added,
   independent of the centroids, and are used as exact anchors for quantile
   0.0 / 1.0. *)

structure Tdigest :> TDIGEST =
struct

  type centroid = real * real * real * real    (* (mean, weight, first, last) *)

  type t = { compression : int,
             centroids : centroid list,        (* sorted by mean *)
             buffer : centroid list,           (* unsorted *)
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

  fun mergeSorted (xs : centroid list, ys : centroid list) =
    let
      fun go ([], ys, acc) = List.revAppend (acc, ys)
        | go (xs, [], acc) = List.revAppend (acc, xs)
        | go (xs as (x as (mx, _, _, _)) :: xt,
              ys as (y as (my, _, _, _)) :: yt, acc) =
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
    if delta <= 2.0 then 2.0     (* everything fits in one centroid *)
    else let val s = Math.sin (Math.pi / delta) in s * s * 1.000000001 end

  fun point (cum, total) =
    let val q = Real.min (cum / total, 1.0)
    in (q, Math.sqrt (q * (1.0 - q))) end

  (* Join neighbours with the same mean. This loses nothing: the estimate
     between their midpoints is flat anyway. It also keeps a value repeated
     many times from being averaged with its neighbours piece by piece. *)
  fun joinEqual ((m, w, a, b) :: (m', w', a', b') :: rest, acc) =
        if Real.== (m, m') then joinEqual ((m, w + w', a, b') :: rest, acc)
        else joinEqual ((m', w', a', b') :: rest, (m, w, a, b) :: acc)
    | joinEqual (cs : centroid list, acc) = List.revAppend (acc, cs)

  (* one greedy pass over centroids sorted by mean. The weights are scaled
     before multiplying so that no product overflows, and the merged mean is
     kept between its inputs. *)
  fun pass (_, []) = []
    | pass (delta, c0 :: rest) =
        let
          val limit = chordLimit delta
          val total = List.foldl (fn ((_, w, _, _), s) => s + w) (#2 c0) rest
          (* (qL, sL): point where the open centroid c starts;
             cum: weight before it. *)
          fun go ([], _, _, c, acc) = rev (c :: acc)
            | go ((c' as (m', w', _, _)) :: cs, (qL, sL), cum,
                  c as (m, w, _, _), acc) =
                let
                  val w2 = w + w'
                  val (qR, sR) = point (cum + w2, total)
                  val dq = qR - qL
                  val ds = sR - sL
                in
                  if dq * dq + ds * ds <= limit then
                    go (cs, (qL, sL), cum,
                        (clamp (m, m', m * (w / w2) + m' * (w' / w2)), w2,
                         w2 / 2.0, w2 / 2.0), acc)
                  else
                    go (cs, point (cum + w, total), cum + w, c', c :: acc)
                end
        in go (rest, (0.0, 0.0), 0.0, c0, []) end

  (* Reduce to at most comp centroids. delta = comp always achieves that but
     usually leaves only about half of them, so try finer scales first. *)
  fun reduce (comp, cs) =
    let
      fun try [] = pass (real comp, cs)
        | try (f :: fs) =
            let val cs' = pass (f * real comp, cs)
            in if length cs' <= comp then cs' else try fs end
    in if length cs <= comp then cs else try [2.0, 1.8, 1.6, 1.4, 1.2] end

  (* fold the buffer into the centroids. Nothing is merged while everything
     fits, so a digest of at most `compression` distinct values is lossless.
     Among equal values the newest comes first. *)
  fun flush (t as { compression = comp, centroids, buffer, nbuf, total,
                    minV, maxV } : t) : t =
    if nbuf = 0 then t
    else
      let
        val cs = mergeSorted (sort buffer, centroids)
        val centroids' = if length cs <= comp then cs
                         else reduce (comp, joinEqual (cs, []))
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
        { compression = comp, centroids = centroids, 
          buffer = (v, w, w / 2.0, w / 2.0) :: buffer,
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

  (* boundary points (cumulative-rank, value): the true min at rank 0, the
     mean of each centroid where its flat part starts and ends (one point
     unless it holds equal values), and the true max at rank = total weight.
     Ranks never decrease. *)
  fun boundaryPoints (centroids, total, minv, maxv) =
    let
      fun go (_, [], acc) = List.revAppend (acc, [(total, maxv)])
        | go (cum, (m, w, a, b) :: rest, acc) =
            let val r = cum + a
                val acc = (r, m) :: acc
            in go (cum + w, rest,
                   if w > a + b then (Real.max (r, cum + (w - b)), m) :: acc else acc)
            end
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
