(* Tests for sml-tdigest: a merging t-digest with the k1 scale function (see
   the note in tdigest.sig). Reference quantiles are computed by hand from sorted plain
   lists, never from a third-party numeric vector; tolerances are generous
   (this is an approximate structure) but tight enough to catch a genuinely
   broken implementation. NEVER print a real via Real.toString: use fmtR. *)

structure Tests =
struct
  open Harness
  structure T = Tdigest

  fun fmtR r = Real.fmt (StringCvt.FIX (SOME 4)) (if Real.== (r, 0.0) then 0.0 else r)

  fun runAll () =
    let
      (* ------------------- (a) structural: repeated value ------- *)
      val () = section "single repeated value"
      val v = 42.0
      val rep = List.foldl (fn (_, t) => T.add t v) T.empty (List.tabulate (25, fn i => i))
      val () = checkInt "count = 25" (25, Real.round (T.count rep))
      val ps = [0.0, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0]
      val () =
        List.app
          (fn p => check ("quantile " ^ fmtR p ^ " = " ^ fmtR v ^ " exactly")
                          (Real.== (T.quantile rep p, v)))
          ps
      val () = check "median = v exactly" (Real.== (T.median rep, v))

      (* ------------------- structural: empty digest -------------- *)
      val () = section "empty digest"
      val () = checkInt "empty count = 0" (0, Real.round (T.count T.empty))
      val () = checkInt "empty size = 0" (0, T.size T.empty)
      val () = checkInt "default compression = 100" (100, T.compression T.empty)
      val () = checkRaises "quantile on empty digest raises" (fn () => T.quantile T.empty 0.5)

      (* ------------------- (b) accuracy: 0..100 uniform ----------- *)
      val () = section "accuracy: 0.0 .. 100.0 uniform"
      val xs = List.tabulate (101, fn i => real i)   (* 0.0, 1.0, ..., 100.0 *)
      val d = List.foldl (fn (x, t) => T.add t x) T.empty xs
      val () = checkInt "count = 101" (101, Real.round (T.count d))
      (* true reference quantiles from the fully-known sorted list *)
      val trueMin = 0.0
      val trueMax = 100.0
      val trueMedian = 50.0
      val () = checkRealTol 1E~9 "quantile 0.0 = true min exactly" (trueMin, T.quantile d 0.0)
      val () = checkRealTol 1E~9 "quantile 1.0 = true max exactly" (trueMax, T.quantile d 1.0)
      val () = checkRealTol 5.0 "quantile 0.5 within 5 of true median" (trueMedian, T.quantile d 0.5)
      val () = checkRealTol 5.0 "quantile 0.25 within 5 of true p25 (25.0)" (25.0, T.quantile d 0.25)
      val () = checkRealTol 5.0 "quantile 0.75 within 5 of true p75 (75.0)" (75.0, T.quantile d 0.75)
      val () = check "quantile is monotonic non-decreasing across p"
                 (let
                    val samples = List.tabulate (11, fn i => real i * 0.1)
                    val vals = List.map (T.quantile d) samples
                    fun monotonic [] = true
                      | monotonic [_] = true
                      | monotonic (a :: (rest as b :: _)) = a <= b andalso monotonic rest
                  in monotonic vals end)

      (* ------------------- addWeighted --------------------------- *)
      val () = section "addWeighted"
      val w = T.addWeighted T.empty 10.0 3.0
      val () = checkRealTol 1E~9 "count after single weighted add" (3.0, T.count w)
      val () = checkRealTol 1E~9 "quantile anywhere = the single value" (10.0, T.quantile w 0.5)
      val w0 = T.addWeighted w 999.0 0.0
      val () = checkRealTol 1E~9 "addWeighted with weight 0 is a no-op (count)" (3.0, T.count w0)
      val () = checkInt "addWeighted with weight 0 is a no-op (size)" (T.size w, T.size w0)
      val () = checkRaises "addWeighted with negative weight raises"
                 (fn () => T.addWeighted T.empty 1.0 ~1.0)

      (* ------------------- quantile domain errors ----------------- *)
      val () = section "quantile domain errors"
      val () = checkRaises "quantile p < 0 raises" (fn () => T.quantile d ~0.1)
      val () = checkRaises "quantile p > 1 raises" (fn () => T.quantile d 1.1)

      (* ------------------- compression bound ----------------------- *)
      val () = section "compression bound"
      val small = T.make 20
      val () = checkInt "custom compression" (20, T.compression small)
      val manyXs = List.tabulate (500, fn i => real i)  (* 0.0 .. 499.0 *)
      val bounded = List.foldl (fn (x, t) => T.add t x) small manyXs
      val () = checkInt "count = 500" (500, Real.round (T.count bounded))
      val () = check "size never exceeds compression bound"
                 (T.size bounded <= 20)
      val () = checkRealTol 1E~9 "quantile 0.0 = true min exactly (bounded)" (0.0, T.quantile bounded 0.0)
      val () = checkRealTol 1E~9 "quantile 1.0 = true max exactly (bounded)" (499.0, T.quantile bounded 1.0)
      val () = checkRealTol 30.0 "quantile 0.5 within 30 of true median (heavy compression)"
                 (249.5, T.quantile bounded 0.5)

      val () = checkRaises "make with compression 0 raises" (fn () => T.make 0)
      val () = checkRaises "make with negative compression raises" (fn () => T.make ~5)

      (* ------------------- rounding and overflow -------------------- *)
      val () = section "quantile stays inside [min, max]"
      fun ofList c vs = List.foldl (fn (x, t) => T.add t x) (T.make c) vs
      fun inside (lo, hi) t =
        List.all (fn i => let val q = T.quantile t (real i / 100.0)
                          in q >= lo andalso q <= hi end) (List.tabulate (101, fn i => i))
      val tenths = ofList 1 [0.1, 0.1, 0.1]
      val () = check "repeated 0.1 merged: every quantile is 0.1" (inside (0.1, 0.1) tenths)
      val big = ofList 1 [1E308, 1E308]
      val () = check "merging 1E308 twice does not overflow" (inside (1E308, 1E308) big)
      val () = check "quantile between ~1E308 and 1E308 does not overflow"
                 (inside (~1E308, 1E308) (ofList 5 [~1E308, 1E308]))
      val neg = ofList 1 [~3.1, ~0.9]
      val () = check "quantile 1.0 is the exact max" (Real.== (T.quantile neg 1.0, ~0.9))
      val () = check "quantile 0.0 is the exact min" (Real.== (T.quantile neg 0.0, ~3.1))

      (* ------------------- non-finite input ------------------------- *)
      val () = section "non-finite values and weights are rejected"
      val inf = 1.0 / 0.0
      val nan = inf - inf
      val () = checkRaises "add NaN raises" (fn () => T.add T.empty nan)
      val () = checkRaises "add infinity raises" (fn () => T.add T.empty inf)
      val () = checkRaises "add ~infinity raises" (fn () => T.add T.empty (~inf))
      val () = checkRaises "NaN weight raises" (fn () => T.addWeighted T.empty 1.0 nan)
      val () = checkRaises "infinite weight raises" (fn () => T.addWeighted T.empty 1.0 inf)
      val () = checkRaises "total weight overflow raises"
                 (fn () => T.addWeighted (T.addWeighted T.empty 1.0 1E308) 2.0 1E308)

      (* ------------------- rank error ------------------------------- *)
      (* Park-Miller generator in Schrage's form: every step fits in 32 bits. *)
      val seed = ref 1
      fun next () =
        let
          val h = !seed div 127773 and l = !seed mod 127773
          val s = 16807 * l - 2836 * h
        in seed := (if s > 0 then s else s + 2147483647); !seed end
      fun unif () = real (next ()) / 2147483647.0
      fun normal () = Math.sqrt (~2.0 * Math.ln (unif ())) * Math.cos (2.0 * Math.pi * unif ())
      fun sample n f = List.tabulate (n, fn _ => f ())

      fun sorted [] = []
        | sorted [x] = [x : real]
        | sorted xs =
            let
              fun split (a :: b :: r, l, m) = split (r, a :: l, b :: m)
                | split (r, l, m) = (r @ l, m)
              fun join ([], b, acc) = List.revAppend (acc, b)
                | join (a, [], acc) = List.revAppend (acc, a)
                | join (x :: a, y :: b, acc) =
                    if x <= y then join (a, y :: b, x :: acc) else join (x :: a, b, y :: acc)
              val (l, m) = split (xs, [], [])
            in join (sorted l, sorted m, []) end

      (* the worst distance, over p = 0.001 .. 0.999, from p to the interval
         [share of samples < x, share of samples <= x], x = quantile t p *)
      fun worstRankError xs t =
        let
          val v = Vector.fromList (sorted xs)
          val n = Vector.length v
          fun share below =
            let fun go (lo, hi) =
                  if lo >= hi then real lo / real n
                  else let val mid = (lo + hi) div 2
                       in if below (Vector.sub (v, mid)) then go (mid + 1, hi) else go (lo, mid) end
            in go (0, n) end
          fun err p =
            let
              val x = T.quantile t p
              val lo = share (fn y => y < x) and hi = share (fn y => y <= x)
            in Real.max (0.0, Real.max (lo - p, p - hi)) end
        in List.foldl (fn (i, m) => Real.max (m, err (real i / 1000.0))) 0.0
                      (List.tabulate (999, fn i => i + 1)) end

      val n = 5000
      val uniform = sample n unif
      val logNormal = sample n (fn () => Math.exp (3.0 * normal ()))
      val steep = List.tabulate (2000, fn i => Math.pow (1.0001, real i * real i / 10.0))
      (* name, samples, largest rank error allowed at compression 100 *)
      val datasets =
        [ ("uniform", uniform, 0.01),
          ("normal", sample n normal, 0.01),
          ("exponential", sample n (fn () => ~ (Math.ln (unif ()))), 0.01),
          ("log-normal", logNormal, 0.01),
          ("heavy-tailed (Pareto 0.5)",
           sample n (fn () => let val x = unif () in 1.0 / (x * x) end), 0.01),
          ("sorted uniform", sorted uniform, 0.01),
          ("reversed uniform", rev (sorted uniform), 0.01),
          ("sorted log-normal", sorted logNormal, 0.01),
          ("reversed log-normal", rev (sorted logNormal), 0.01),
          ("1.0001^(i^2/10)", steep, 0.015),
          ("2000/(2000-i)", List.tabulate (2000, fn i => 2000.0 / real (2000 - i)), 0.015),
          ("10 distinct values", sample n (fn () => real (next () mod 10)), 0.08),
          ("90% zeros", sample n (fn () => if unif () < 0.9 then 0.0 else unif ()), 0.08) ]

      val () = section "rank error, compression 100"
      val () =
        List.app
          (fn (name, xs, tol) =>
             let val t = ofList 100 xs
             in
               check (name ^ ": rank error") (worstRankError xs t <= tol);
               check (name ^ ": size within compression") (T.size t <= 100)
             end)
          datasets
      (* true median 2.2E4; closest-gap merging answered 4.6E13 *)
      val () = check "skewed median is of the right magnitude"
                 (let val m = T.median (ofList 100 steep) in m > 2.0E4 andalso m < 2.5E4 end)

      val () = section "lossless up to `compression` samples"
      val few = List.tabulate (128, fn i => Math.pow (2.0, real ((i * 37) mod 128)))
      val fewT = ofList 128 few
      val () = checkInt "128 samples kept apart" (128, T.size fewT)
      val () = check "each sample is found at its own rank"
                 (List.all (fn i => Real.== (T.quantile fewT ((real i + 0.5) / 128.0),
                                             Math.pow (2.0, real i)))
                    [0, 1, 31, 63, 64, 90, 126, 127])
      val () = checkInt "size at the smallest compression" (1, T.size (ofList 1 uniform))
      val () = check "size within an odd compression" (T.size (ofList 7 uniform) <= 7)

      (* ------------------- repeated values -------------------------- *)
      val () = section "values repeated many times"
      (* i mod 10 for i < 5000: value j holds the ranks 500 j .. 500 (j + 1),
         and the estimate must be j between its first and last sample *)
      val digits = List.tabulate (5000, fn i => real (i mod 10))
      fun exactDigits t =
        List.all (fn (j, r) => Real.== (T.quantile t ((real (500 * j) + r) / 5000.0), real j))
                 (List.concat (List.tabulate (10, fn j => [(j, 1.0), (j, 250.0), (j, 499.0)])))
      val () = List.app
                 (fn c => check ("10 values at compression " ^ Int.toString c ^ " are exact")
                                (exactDigits (ofList c digits)))
                 [10, 20, 100]
      val () = check "10 values from merged digests are exact"
                 (exactDigits (T.merge (ofList 20 (List.take (digits, 1700)),
                                        ofList 100 (List.drop (digits, 1700)))))
      (* 900 zeros, then 100 values above: the zeros must not be averaged *)
      val zeros = List.tabulate (1000, fn i => if i mod 10 = 0 then real (i + 1) else 0.0)
      val () = check "90% zeros: zero up to p = 0.899"
                 (List.all (fn i => Real.== (T.quantile (ofList 20 zeros) (real i / 1000.0), 0.0))
                           (List.tabulate (900, fn i => i)))
      val () = check "the allowed centroids are used" (T.size (ofList 100 uniform) > 75)

      (* ------------------- merge ------------------------------------ *)
      val () = section "merge"
      fun parts k xs =      (* k interleaved parts *)
        List.tabulate (k, fn j =>
          #2 (List.foldl (fn (x, (i, acc)) => (i + 1, if i mod k = j then x :: acc else acc))
                         (0, []) xs))
      fun mergeAll ts = List.foldl (fn (t, acc) => T.merge (acc, t)) T.empty ts
      val () =
        List.app
          (fn (name, xs, tol) =>
             let val t = mergeAll (List.map (ofList 100) (parts 10 xs))
             in
               check (name ^ ": rank error of 10 merged digests") (worstRankError xs t <= tol);
               check (name ^ ": merged count and size")
                     (Real.== (T.count t, real (length xs)) andalso T.size t <= 100)
             end)
          datasets
      val left = ofList 100 [5.0, 1.0, 3.0] and right = ofList 20 [4.0, ~2.0]
      val lr = T.merge (left, right)
      val () = checkReal "merged minimum" (~2.0, T.quantile lr 0.0)
      val () = checkReal "merged median" (3.0, T.median lr)
      val () = checkReal "merged maximum" (5.0, T.quantile lr 1.0)
      val () = checkInt "compression of the first" (100, T.compression lr)
      val () = checkInt "compression of an empty first" (7, T.compression (T.merge (T.make 7, left)))
      val () = checkReal "empty first keeps the samples" (3.0, T.median (T.merge (T.make 7, left)))
      val () = checkReal "empty second changes nothing" (3.0, T.median (T.merge (left, T.make 7)))
      val () = checkReal "two empty digests" (0.0, T.count (T.merge (T.empty, T.empty)))
      val () = checkRaises "merged weight overflow raises"
                 (fn () => T.merge (T.addWeighted T.empty 1.0 1E308, T.addWeighted T.empty 2.0 1E308))
    in
      Harness.run ()
    end

  val run = runAll
end
