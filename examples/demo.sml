(* demo.sml - t-digest walkthrough over a fixed 0.0 .. 100.0 dataset, plus a
   heavily-compressed digest over a larger range showing the size bound in
   action. Deterministic: identical output on every run and both compilers.
   Never prints a real via Real.toString -- always fixed-decimal via fmtR. *)

structure T = Tdigest

fun fmtR r = Real.fmt (StringCvt.FIX (SOME 4)) (if Real.== (r, 0.0) then 0.0 else r)

fun pad w s = if String.size s >= w then s
              else s ^ String.implode (List.tabulate (w - String.size s, fn _ => #" "))

val () = print "t-digest over 0.0 .. 100.0 (101 points, default compression 100):\n"
val xs = List.tabulate (101, fn i => real i)
val d = List.foldl (fn (x, t) => T.add t x) T.empty xs
val () = print ("  count      = " ^ fmtR (T.count d) ^ "\n")
val () = print ("  centroids  = " ^ Int.toString (T.size d) ^ "\n")
val () =
  List.app
    (fn p => print ("  quantile " ^ pad 5 (fmtR p) ^ " = " ^ fmtR (T.quantile d p) ^ "\n"))
    [0.0, 0.25, 0.5, 0.75, 1.0]

val () = print "\nheavily-compressed digest over 0.0 .. 499.0 (compression = 20):\n"
val bigXs = List.tabulate (500, fn i => real i)
val small = List.foldl (fn (x, t) => T.add t x) (T.make 20) bigXs
val () = print ("  count      = " ^ fmtR (T.count small) ^ "\n")
val () = print ("  centroids  = " ^ Int.toString (T.size small) ^ " (bound = "
                ^ Int.toString (T.compression small) ^ ")\n")
val () =
  List.app
    (fn p => print ("  quantile " ^ pad 5 (fmtR p) ^ " = " ^ fmtR (T.quantile small p) ^ "\n"))
    [0.0, 0.5, 1.0]
