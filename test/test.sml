(* Tests for sml-tdigest: a simplified "merging digest" approximate quantile
   sketch (see the note in tdigest.sig -- this is NOT the full paper
   algorithm). Reference quantiles are computed by hand from sorted plain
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
    in
      Harness.run ()
    end

  val run = runAll
end
