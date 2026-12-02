open Cvx

let invalid fmt = Printf.ksprintf invalid_arg fmt

(* diag(f(rate)) x, for a nonnegative rate per entry of x. *)
let weighted name ?(by = Fun.id) rate x =
  let n = dim x in
  if Array.length rate <> n
  then invalid "%s: %d rates for %d assets" name (Array.length rate) n;
  Array.iteri
    (fun i r ->
       if not (Float.is_finite r && r >= 0.0)
       then invalid "%s: the rate of asset %d is %g" name i r)
    rate;
  mul
    (sparse
       (Sparse.Csc.of_triplets
          ~nrows:n
          ~ncols:n
          (List.init n (fun i -> i, i, by rate.(i)))))
    x
;;

(* Fᵀw, for loadings F with a row per asset and a column per factor. *)
let exposures_of name loadings w =
  let n = dim w in
  if Array.length loadings <> n
  then invalid "%s: %d rows of loadings for %d assets" name (Array.length loadings) n;
  let k = if n = 0 then 0 else Array.length loadings.(0) in
  Array.iteri
    (fun i row ->
       if Array.length row <> k
       then
         invalid "%s: asset %d has %d loadings for %d factors" name i (Array.length row) k)
    loadings;
  mul (mat (Array.init k (fun a -> Array.init n (fun i -> loadings.(i).(a))))) w
;;

let exposures ~loadings w = exposures_of "exposures" loadings w

(* sqrt (wᵀ sigma w), as ‖Fw‖ for F with FᵀF = sigma. *)
let root_norm sigma w =
  let rows = Psd.factor sigma in
  let entries =
    List.concat
      (List.mapi (fun i row -> List.map (fun (j, v) -> i, j, v) row) (Array.to_list rows))
  in
  let factor =
    Sparse.Csc.of_triplets ~nrows:(Array.length rows) ~ncols:(Psd.dim sigma) entries
  in
  norm2 (mul (sparse factor) w)
;;

module Return = struct
  let expected mu w = dot mu w
  let scenarios r w = mul (mat r) w
  let cumulative r w = cumsum (scenarios r w)
  let expected_param mu w = dot_param mu w

  let log_growth r w =
    scale_nonneg
      (nonneg (1.0 /. float_of_int (Array.length r)))
      (sum (log (add (const 1.0) (scenarios r w))))
  ;;

  let worst_case_expected mu ~radius ~shape w =
    sub (dot mu w) (scale_nonneg (nonneg radius) (root_norm shape w))
  ;;

  type component =
    { probability : float
    ; mean : float array
    ; covariance : Psd.t
    }

  (* In a regime the return of [w] is normal, so the mean of
     [exp (-g R)] there is [exp (-g mu'w + g^2/2 w'Sigma w)]. The log of the
     mixture of these is a log-sum-exp of convex quadratics. *)
  let certainty_equivalent ~risk_aversion components w =
    let name = "Return.certainty_equivalent" in
    let g = risk_aversion in
    if not (Float.is_finite g && g > 0.0) then invalid "%s: risk aversion %g" name g;
    if components = [] then invalid "%s: no component" name;
    let total = ref 0.0 in
    let exponents =
      List.mapi
        (fun k c ->
           if not (Float.is_finite c.probability && c.probability > 0.0)
           then invalid "%s: component %d has probability %g" name k c.probability;
           total := !total +. c.probability;
           if Array.length c.mean <> dim w || Psd.dim c.covariance <> dim w
           then
             invalid
               "%s: component %d has %d means and a covariance of %d for %d assets"
               name
               k
               (Array.length c.mean)
               (Psd.dim c.covariance)
               (dim w);
           add
             (sub (const (Float.log c.probability)) (scale g (dot c.mean w)))
             (scale_nonneg (nonneg (g *. g /. 2.0)) (quad_form w c.covariance)))
        components
    in
    if Float.abs (!total -. 1.0) > 1e-9
    then invalid "%s: the probabilities sum to %g" name !total;
    neg (scale_nonneg (nonneg (1.0 /. g)) (log_sum_exp (concat exponents)))
  ;;
end

module Risk = struct
  let variance sigma w = quad_form w sigma
  let volatility = root_norm

  let factor_variance ~loadings ~factor_cov ~specific w =
    let name = "Risk.factor_variance" in
    let exposure = exposures_of name loadings w in
    if dim exposure <> Psd.dim factor_cov
    then
      invalid
        "%s: %d loadings per asset for %d factors"
        name
        (dim exposure)
        (Psd.dim factor_cov);
    add
      (quad_form exposure factor_cov)
      (sum_squares (weighted name ~by:Float.sqrt specific w))
  ;;

  let tracking_error sigma ~benchmark w = variance sigma (sub w (vec benchmark))

  let empirical_tracking_error r ~benchmark w =
    let periods = Array.length r in
    if Array.length benchmark <> periods
    then
      invalid
        "Risk.empirical_tracking_error: %d benchmark returns for %d periods"
        (Array.length benchmark)
        periods;
    scale_nonneg
      (nonneg (1.0 /. float_of_int periods))
      (sum_squares (sub (mul (mat r) w) (vec benchmark)))
  ;;

  (* The Huber function of x is the least of v² + 2M |x - v| over v. *)
  let huber_tracking_error r ~benchmark ~threshold w =
    let periods = Array.length r in
    if Array.length benchmark <> periods
    then
      invalid
        "Risk.huber_tracking_error: %d benchmark returns for %d periods"
        (Array.length benchmark)
        periods;
    if not (Float.is_finite threshold && threshold > 0.0)
    then invalid "Risk.huber_tracking_error: threshold %g" threshold;
    let within = var ~name:"within the threshold" periods in
    let miss = sub (mul (mat r) w) (vec benchmark) in
    scale_nonneg
      (nonneg (1.0 /. float_of_int periods))
      (add
         (sum_squares within)
         (scale_nonneg (nonneg (2.0 *. threshold)) (norm1 (sub miss within))))
  ;;

  let worst_case_volatility r ~radius w =
    if not (Float.is_finite radius && radius >= 0.0)
    then invalid "Risk.worst_case_volatility: radius %g" radius;
    scale_nonneg
      (nonneg (1.0 /. Float.sqrt (float_of_int (Array.length r))))
      (add (norm2 (mul (mat r) w)) (scale_nonneg (nonneg radius) (norm2 w)))
  ;;

  let worst_case_variance sigmas w =
    if sigmas = [] then invalid "Risk.worst_case_variance: no covariance matrices";
    max (concat (List.map (fun sigma -> variance sigma w) sigmas))
  ;;

  let check_order order =
    if not (Float.is_finite order && order >= 1.0)
    then
      invalid "Risk.lower_partial_moment: order %g, expected a finite number >= 1" order
  ;;

  let check_level level =
    if not (level > 0.0 && level < 1.0)
    then invalid "Risk.cvar: level %g, expected a number strictly between 0 and 1" level
  ;;

  (* The mean of the entries of a convex expression. *)
  let mean_of count e = scale_nonneg (nonneg (1.0 /. float_of_int count)) e
  let centred losses = sub losses (scale (1.0 /. float_of_int (dim losses)) (sum losses))
  let mean_absolute_deviation losses = mean_of (dim losses) (norm1 (centred losses))
  let semivariance losses = mean_of (dim losses) (sum_squares_pos (centred losses))

  let lower_partial_moment ~order ?(target = 0.0) losses =
    check_order order;
    let shortfall = add losses (const target) in
    mean_of
      (dim losses)
      (if order = 1.0
       then sum (pos shortfall)
       else if order = 2.0
       then sum_squares_pos shortfall
       else sum (power_pos shortfall order))
  ;;

  let worst_case losses = max losses

  (* Rockafellar and Uryasev: the minimum over the threshold of
     threshold + mean (loss - threshold)₊ / (1 - level). *)
  let cvar ~level losses =
    check_level level;
    let threshold = var ~name:"cvar threshold" 1 in
    let tail = 1.0 /. ((1.0 -. level) *. float_of_int (dim losses)) in
    add threshold (scale_nonneg (nonneg tail) (sum (pos (sub losses threshold))))
  ;;

  type constrained =
    { value : (yes, no) t
    ; subject_to : Constraint.t
    }

  (* The largest wᵀSw over positive semidefinite S between the limits is the
     least of tr (U hi) - tr (L lo) over hi, lo >= 0 with hi - lo - wwᵀ
     positive semidefinite: the multipliers of the two limits. *)
  let worst_case_variance_box ~lower ~upper w =
    let n = dim w in
    let check name m =
      if Array.length m <> n || Array.exists (fun row -> Array.length row <> n) m
      then invalid "Risk.worst_case_variance_box: the %s limit is not %d by %d" name n n;
      Array.iteri
        (fun i row ->
           Array.iteri
             (fun j v ->
                if not (Float.is_finite v && v = m.(j).(i))
                then
                  invalid
                    "Risk.worst_case_variance_box: the %s limit is not symmetric and \
                     finite at (%d, %d)"
                    name
                    i
                    j)
             row)
        m
    in
    check "lower" lower;
    check "upper" upper;
    Array.iteri
      (fun i row ->
         Array.iteri
           (fun j l ->
              if l > upper.(i).(j)
              then
                invalid
                  "Risk.worst_case_variance_box: the lower limit is above the upper at \
                   (%d, %d)"
                  i
                  j)
           row)
      lower;
    let hi = Sym.var ~name:"upper multiplier" n
    and lo = Sym.var ~name:"lower multiplier" n in
    let gap = Sym.sub hi lo in
    let block =
      Sym.init (n + 1) (fun i j ->
        if i < n then Sym.get gap i j else if j < n then index w j else const 1.0)
    in
    { value = affine (sub (Sym.dot upper hi) (Sym.dot lower lo))
    ; subject_to =
        Constraint.all
          (List.map
             (Constraint.named "worst-case variance")
             [ Sym.psd block
             ; ge (Sym.entries hi) (const 0.0)
             ; ge (Sym.entries lo) (const 0.0)
             ])
    }
  ;;

  (* The largest tr (S ww') over positive semidefinite S in the ellipsoid is
     the least of tr (E m) + radius |F vec m| over m with m - ww' positive
     semidefinite, where F'F is the shape: m - ww' is the multiplier of
     S being positive semidefinite. *)
  let worst_case_variance_ellipsoid sigma ~radius ~shape w =
    let n = dim w in
    if Psd.dim sigma <> n
    then
      invalid
        "Risk.worst_case_variance_ellipsoid: a covariance of %d assets for %d"
        (Psd.dim sigma)
        n;
    if Psd.dim shape <> n * n
    then
      invalid
        "Risk.worst_case_variance_ellipsoid: a shape of dimension %d for %d entries"
        (Psd.dim shape)
        (n * n);
    if not (Float.is_finite radius && radius >= 0.0)
    then invalid "Risk.worst_case_variance_ellipsoid: radius %g" radius;
    let m = Sym.var ~name:"second moment" n in
    let block =
      Sym.init (n + 1) (fun i j ->
        if i < n then Sym.get m i j else if j < n then index w j else const 1.0)
    in
    { value =
        add
          (Sym.dot (Psd.to_matrix sigma) m)
          (scale_nonneg (nonneg radius) (root_norm shape (Sym.entries m)))
    ; subject_to = Constraint.named "worst-case variance" (Sym.psd block)
    }
  ;;

  module Covariance = struct
    type t = (yes, yes) Cvx.t array

    let create ?(name = "covariance") assets =
      if assets < 1 then invalid "Risk.Covariance.create: %d assets" assets;
      Array.init assets (fun i -> param (Printf.sprintf "%s root %d" name i) assets)
    ;;

    let variance rows w =
      sum_squares (concat (Array.to_list (Array.map (fun row -> dot_param row w) rows)))
    ;;

    (* The rows of F with FᵀF = sigma, as many as there are assets. A matrix
       given by more rows than that is factorized again. *)
    let bind rows sigma =
      let n = Array.length rows in
      if Psd.dim sigma <> n
      then
        invalid "Risk.Covariance.bind: a covariance of %d assets for %d" (Psd.dim sigma) n;
      let factor =
        let given = Psd.factor sigma in
        if Array.length given <= n
        then given
        else Psd.factor (Psd.of_matrix (Psd.to_matrix sigma))
      in
      List.init n (fun i ->
        let values = Array.make n 0.0 in
        if i < Array.length factor
        then List.iter (fun (j, v) -> values.(j) <- v) factor.(i);
        Cvx.bind rows.(i) values)
    ;;
  end

  (* A ceiling that is above the path and above zero and never falls, with
     the constraints that say so. It is the running maximum when it is pushed
     down as far as it goes. *)
  let ceiling_over (path : (yes, yes) t) =
    let periods = dim path in
    let ceiling = var ~name:"running maximum" periods in
    let rising =
      if periods = 1
      then []
      else
        [ ge
            (slice ceiling ~pos:1 ~len:(periods - 1))
            (slice ceiling ~pos:0 ~len:(periods - 1))
        ]
    in
    ceiling, ge ceiling path :: ge ceiling (const 0.0) :: rising
  ;;

  let drawdowns path =
    let ceiling, above = ceiling_over path in
    { value = affine (sub ceiling path)
    ; subject_to = Constraint.all (List.map (Constraint.named "drawdown") above)
    }
  ;;

  let max_drawdown path =
    let falls = drawdowns path in
    { falls with value = max falls.value }
  ;;

  let average_drawdown path =
    let falls = drawdowns path in
    { falls with
      value = scale_nonneg (nonneg (1.0 /. float_of_int (dim path))) (sum falls.value)
    }
  ;;

  let cdar ~level path =
    let falls = drawdowns path in
    { falls with value = cvar ~level falls.value }
  ;;

  (* The infimum over t > 0 of t log (mean exp (loss / t)) - t log (1 - level).
     With s >= t log sum exp (loss / t), which holds when there are u with
     loss_i - s <= t log (u_i / t) and sum u <= t, it is s - t log (count (1 - level)). *)
  let evar ~level losses =
    check_level level;
    let count = dim losses in
    let s = var ~name:"evar bound" 1
    and t = var ~name:"evar scale" 1 in
    let u = var ~name:"evar shares" count in
    { value = sub s (scale (Float.log (float_of_int count *. (1.0 -. level))) t)
    ; subject_to =
        Constraint.all
          (List.map
             (Constraint.named "evar")
             [ le (sub losses s) (neg (rel_entr t u)); le (sum u) t ])
    }
  ;;

  module Value = struct
    let checked name losses =
      if Array.length losses = 0 then invalid "Risk.Value.%s: no losses" name;
      Array.iteri
        (fun i l ->
           if not (Float.is_finite l)
           then invalid "Risk.Value.%s: entry %d is %g" name i l)
        losses;
      float_of_int (Array.length losses)
    ;;

    let total = Array.fold_left ( +. ) 0.0

    let mean_by f losses =
      total (Array.map f losses) /. float_of_int (Array.length losses)
    ;;

    let mean_absolute_deviation losses =
      let count = checked "mean_absolute_deviation" losses in
      let mean = total losses /. count in
      mean_by (fun l -> Float.abs (l -. mean)) losses
    ;;

    let semivariance losses =
      let count = checked "semivariance" losses in
      let mean = total losses /. count in
      mean_by (fun l -> Float.pow (Float.max 0.0 (l -. mean)) 2.0) losses
    ;;

    let lower_partial_moment ~order ?(target = 0.0) losses =
      check_order order;
      if not (Float.is_finite target)
      then invalid "Risk.Value.lower_partial_moment: target %g" target;
      ignore (checked "lower_partial_moment" losses);
      mean_by (fun l -> Float.pow (Float.max 0.0 (l +. target)) order) losses
    ;;

    let worst_case losses =
      ignore (checked "worst_case" losses);
      Array.fold_left Float.max Float.neg_infinity losses
    ;;

    (* The worst (1 - level) * count losses, the last of them counted in
       part when that number is not whole. *)
    let cvar ~level losses =
      check_level level;
      let count = checked "cvar" losses in
      let sorted = Array.copy losses in
      Array.sort (fun a b -> Float.compare b a) sorted;
      let tail = (1.0 -. level) *. count in
      let whole = Stdlib.min (Array.length losses) (int_of_float tail) in
      let part = tail -. float_of_int whole in
      let sum = ref 0.0 in
      for i = 0 to whole - 1 do
        sum := !sum +. sorted.(i)
      done;
      if whole < Array.length losses then sum := !sum +. (part *. sorted.(whole));
      !sum /. tail
    ;;

    let falls name path =
      ignore (checked name path);
      let ceiling = ref 0.0 in
      Array.map
        (fun level ->
           ceiling := Float.max !ceiling level;
           !ceiling -. level)
        path
    ;;

    let max_drawdown path = worst_case (falls "max_drawdown" path)

    let average_drawdown path =
      total (falls "average_drawdown" path) /. float_of_int (Array.length path)
    ;;

    let cdar ~level path = cvar ~level (falls "cdar" path)

    (* The function of t above is convex, so it has one valley. Searched by
       golden section over log t, between scales far below and far above the
       spread of the losses. *)
    let evar ~level losses =
      check_level level;
      let count = checked "evar" losses in
      let worst = worst_case losses in
      let spread = worst -. Array.fold_left Float.min Float.infinity losses in
      if spread = 0.0
      then worst
      else (
        let at log_t =
          let t = Float.exp log_t in
          (* t log mean exp (loss / t), with the largest term taken out. *)
          let sum = total (Array.map (fun l -> Float.exp ((l -. worst) /. t)) losses) in
          worst +. (t *. Float.log (sum /. count)) -. (t *. Float.log (1.0 -. level))
        in
        let ratio = (Float.sqrt 5.0 -. 1.0) /. 2.0 in
        let rec search lo hi steps =
          if steps = 0
          then at ((lo +. hi) /. 2.0)
          else (
            let a = hi -. (ratio *. (hi -. lo))
            and b = lo +. (ratio *. (hi -. lo)) in
            if at a <= at b then search lo b (steps - 1) else search a hi (steps - 1))
        in
        Float.min
          worst
          (search (Float.log (spread *. 1e-6)) (Float.log (spread *. 1e6)) 200))
    ;;
  end

  let drawdown_aversion ?least_cushion ~limit ~drawdown risk_aversion =
    let name = "Risk.drawdown_aversion" in
    if not (Float.is_finite risk_aversion && risk_aversion > 0.0)
    then invalid "%s: risk aversion %g" name risk_aversion;
    if not (limit > 0.0 && limit < 1.0) then invalid "%s: a limit of %g" name limit;
    if not (drawdown >= 0.0 && drawdown <= 1.0)
    then invalid "%s: a drawdown of %g" name drawdown;
    let least = Option.value least_cushion ~default:(limit /. 100.0) in
    if not (least > 0.0 && least <= limit) then invalid "%s: a cushion of %g" name least;
    risk_aversion *. limit /. Float.max least (limit -. drawdown)
  ;;
end

module Cost = struct
  (* [term (diag (by rate) x)], for a term of which a factor [c] on the rates
     is a factor [c] on its value. The largest rate is taken outside, so that
     what is inside has weights of at most one. A rate is small beside a
     weight, and inside it makes the term's own variables as small: a cost of
     a tenth of a percent, written [sum |0.001 z|], took OSQP two hundred
     times the iterations of [0.001 sum |z|] and left it half a percent from
     the best answer. *)
  let costed name ?by rate x term =
    ignore (weighted name rate x);
    let largest = Array.fold_left Float.max 0.0 rate in
    if largest = 0.0
    then term (weighted name ?by rate x)
    else
      scale_nonneg
        (nonneg largest)
        (term (weighted name ?by (Array.map (fun r -> r /. largest) rate) x))
  ;;

  let linear ~rate z = costed "Cost.linear" rate z norm1
  let quadratic ~rate z = costed "Cost.quadratic" ~by:Float.sqrt rate z sum_squares
  let borrow ~rate w = costed "Cost.borrow" rate w (fun x -> sum (neg_part x))
  let turnover z = scale_nonneg (nonneg 0.5) (norm1 z)

  (* sum_i c_i |z_i|^(3/2) with c_i = coefficient * sigma_i / sqrt volume_i,
     written as sum_i |c_i^(2/3) z_i|^(3/2). *)
  let market_impact ?(coefficient = 1.0) ~sigma ~volume z =
    let name = "Cost.market_impact" in
    let n = dim z in
    if Array.length sigma <> n || Array.length volume <> n
    then
      invalid
        "%s: %d volatilities and %d volumes for %d assets"
        name
        (Array.length sigma)
        (Array.length volume)
        n;
    Array.iteri
      (fun i v ->
         if not (Float.is_finite v && v > 0.0)
         then invalid "%s: the volume of asset %d is %g" name i v)
      volume;
    let rate = Array.mapi (fun i s -> coefficient *. s /. Float.sqrt volume.(i)) sigma in
    costed
      name
      ~by:(fun c -> Float.pow c (2.0 /. 3.0))
      rate
      z
      (fun x -> sum (power_abs x 1.5))
  ;;
end

module Limit = struct
  let named = Constraint.named
  let budget w = named "budget" (eq (sum w) (const 1.0))
  let dollar_neutral w = named "dollar neutral" (eq (sum w) (const 0.0))
  let long_only w = named "long only" (ge w (const 0.0))

  let bounds ~lower ~upper w =
    Constraint.all
      [ named "lower bound" (ge w (vec lower)); named "upper bound" (le w (vec upper)) ]
  ;;

  let leverage w l = named "leverage" (le (norm1 w) (const l))

  let concentration w ~largest ~at_most =
    named "concentration" (le (sum_largest (abs w) largest) (const at_most))
  ;;

  let exposure ~loadings ~lower ~upper w =
    let e = exposures_of "Limit.exposure" loadings w in
    Constraint.all
      [ named "lower exposure" (ge e (vec lower))
      ; named "upper exposure" (le e (vec upper))
      ]
  ;;

  let neutral ~loadings w =
    named "neutral" (eq (exposures_of "Limit.neutral" loadings w) (const 0.0))
  ;;

  (* bᵀΣw = 0 *)
  let beta_neutral sigma ~benchmark w =
    let n = Psd.dim sigma in
    if Array.length benchmark <> n
    then
      invalid
        "Limit.beta_neutral: a benchmark of %d weights for %d assets"
        (Array.length benchmark)
        n;
    let m = Psd.to_matrix sigma in
    let covariance =
      Array.init n (fun j ->
        let total = ref 0.0 in
        Array.iteri (fun i b -> total := !total +. (b *. m.(i).(j))) benchmark;
        !total)
    in
    named "beta neutral" (eq (dot covariance w) (const 0.0))
  ;;

  let turnover z ~at_most = named "turnover" (le (Cost.turnover z) (const at_most))

  let participation z ~volume ~at_most =
    if not (Float.is_finite at_most && at_most >= 0.0)
    then invalid "Limit.participation: a share of %g" at_most;
    named "participation" (le (abs z) (vec (Array.map (fun v -> at_most *. v) volume)))
  ;;

  (* With value 1 + path and peak 1 + m, for m the running maximum of the path
     and of zero, (peak - value) / peak <= s is m - path <= s (1 + m), as the
     peak is positive: (1 - s) m - path <= s. A ceiling above m makes the left
     side larger, as 1 - s > 0, so one that is not pushed down only tightens
     the limit, and the limit itself pushes it down. *)
  let relative_drawdown path ~at_most =
    if not (Float.is_finite at_most && at_most >= 0.0 && at_most < 1.0)
    then invalid "Limit.relative_drawdown: a fall of %g" at_most;
    let ceiling, above = Risk.ceiling_over path in
    Constraint.all
      (List.map
         (named "relative drawdown")
         (le (sub (scale (1.0 -. at_most) ceiling) path) (const at_most) :: above))
  ;;

  let risk e ~at_most = named "risk" (le e (const at_most))
  let return e ~at_least = named "return" (ge e (const at_least))
end

module Formulation = struct
  type t =
    { problem : Problem.t
    ; weights : Solution.t -> float array
    }

  type limit =
    | Long_only
    | Lower of float array
    | Upper of float array
    | Leverage of float
    | Return_at_least of float
    | Exposure of
        { loadings : float array array
        ; lower : float array
        ; upper : float array
        }

  (* x / sum x *)
  (* A solver leaves the scale near zero, not at it, where there is none:
     small against the entries it is the sum of. *)
  let normalized name sol x =
    let x = Solution.value sol x in
    let total = Array.fold_left ( +. ) 0.0 x in
    let size = Array.fold_left (fun s v -> s +. Float.abs v) 0.0 x in
    if not (total > 1e-6 *. size)
    then
      invalid
        "Formulation.%s: the solution has no positive total to scale to weights"
        name;
    Array.map (fun v -> v /. total) x
  ;;

  (* With y = w / (excess return of w), the ratio is largest where yᵀΣy is
     smallest subject to (mu - r)ᵀy = 1. The scale sum y stands in for 1 in
     every limit, which is why only limits that scale with w are taken. *)
  let ratio name ~benchmark ~risk_free ~limits ~mu sigma =
    let n = Psd.dim sigma in
    if Array.length mu <> n
    then
      invalid "Formulation.%s: %d expected returns for %d assets" name (Array.length mu) n;
    let y = var ~name:"scaled weights" n in
    let total = sum y in
    let scaled bound = mul (mat (Array.map (fun b -> [| b |]) bound)) total in
    let times bound =
      if Array.length bound <> n
      then invalid "Formulation.%s: %d entries for %d assets" name (Array.length bound) n;
      scaled bound
    in
    let limit = function
      | Long_only -> Constraint.named "long only" (ge y (const 0.0))
      | Lower bound -> Constraint.named "lower bound" (ge y (times bound))
      | Upper bound -> Constraint.named "upper bound" (le y (times bound))
      | Leverage l -> Constraint.named "leverage" (le (norm1 y) (scale l total))
      | Return_at_least floor ->
        Constraint.named "return" (ge (dot mu y) (scale floor total))
      | Exposure { loadings; lower; upper } ->
        let exposure = exposures_of ("Formulation." ^ name) loadings y in
        let factors = dim exposure in
        if Array.length lower <> factors || Array.length upper <> factors
        then
          invalid
            "Formulation.%s: %d lower and %d upper limits for %d factors"
            name
            (Array.length lower)
            (Array.length upper)
            factors;
        Constraint.all
          [ Constraint.named "lower exposure" (ge exposure (scaled lower))
          ; Constraint.named "upper exposure" (le exposure (scaled upper))
          ]
    in
    (* What is held beyond the benchmark, on the same scale. *)
    let active =
      match benchmark with
      | None -> y
      | Some b -> sub y (times b)
    in
    { problem =
        minimize
          (quad_form active sigma)
          ~subject_to:
            (Constraint.named
               "excess return"
               (eq (dot (Array.map (fun m -> m -. risk_free) mu) active) (const 1.0))
             :: Constraint.named "scale" (ge total (const 0.0))
             :: List.map limit limits)
    ; weights = (fun sol -> normalized name sol y)
    }
  ;;

  let max_sharpe ?(risk_free = 0.0) ?(limits = []) ~mu sigma =
    ratio "max_sharpe" ~benchmark:None ~risk_free ~limits ~mu sigma
  ;;

  let max_information_ratio ~limits ~mu ~benchmark sigma =
    if
      not
        (List.exists
           (function
             | Long_only | Lower _ | Upper _ | Leverage _ -> true
             | Return_at_least _ | Exposure _ -> false)
           limits)
    then
      invalid
        "Formulation.max_information_ratio: no limit on the weights; one of Long_only, \
         Lower, Upper or Leverage is needed";
    ratio
      "max_information_ratio"
      ~benchmark:(Some benchmark)
      ~risk_free:0.0
      ~limits
      ~mu
      sigma
  ;;

  (* Spinu's form: at the minimum of xᵀΣx / 2 - sum b_i log x_i,
     x_i (Σx)_i = b_i for every asset. *)
  let risk_parity ?budgets sigma =
    let n = Psd.dim sigma in
    let budgets =
      match budgets with
      | None -> Array.make n (1.0 /. float_of_int n)
      | Some b -> b
    in
    if Array.length budgets <> n
    then
      invalid "Formulation.risk_parity: %d budgets for %d assets" (Array.length budgets) n;
    Array.iteri
      (fun i b ->
         if not (Float.is_finite b && b > 0.0)
         then invalid "Formulation.risk_parity: the budget of asset %d is %g" i b)
      budgets;
    let x = var ~name:"scaled weights" n in
    { problem =
        minimize
          (sub
             (scale_nonneg (nonneg 0.5) (quad_form x sigma))
             (sum_for n (fun i -> scale_nonneg (nonneg budgets.(i)) (log (index x i)))))
    ; weights = (fun sol -> normalized "risk_parity" sol x)
    }
  ;;
end

module Multi_period = struct
  type t =
    { problem : Problem.t
    ; holdings : (yes, yes) Cvx.t
    ; forecasts : (yes, yes) Cvx.t array
    ; plan : (yes, yes) Cvx.t array
    }

  let create ~assets ~horizon ?penalty ?costs ?limits () =
    if assets < 1 || horizon < 1
    then invalid "Multi_period.create: %d assets over %d periods" assets horizon;
    let holdings = param "holdings" assets in
    let forecasts =
      Array.init horizon (fun t -> param (Printf.sprintf "forecast %d" t) assets)
    in
    let weights = var_seq ~name:"weights" horizon assets in
    let plan = Array.init horizon (get weights) in
    let trades t = sub plan.(t) (if t = 0 then holdings else plan.(t - 1)) in
    let gain t =
      let forecast = dot_param forecasts.(t) plan.(t) in
      match penalty with
      | None -> forecast
      | Some penalty ->
        sub forecast (penalty ~period:t ~weights:plan.(t) ~trades:(trades t))
    in
    let limited t =
      Constraint.named
        "budget"
        (match costs with
         | None -> eq (sum plan.(t)) (const 1.0)
         | Some costs ->
           le
             (add
                (affine (sum (trades t)))
                (costs ~period:t ~weights:plan.(t) ~trades:(trades t)))
             (const 0.0))
      ::
      (match limits with
       | None -> []
       | Some limits -> limits ~period:t ~weights:plan.(t) ~trades:(trades t))
    in
    (* With costs paid from the portfolio, what is left of it at the end
       counts as well: the objective is the value after the last period, to
       first order, so a cost is weighed against the gain it buys. *)
    let objective =
      match costs with
      | None -> sum_for horizon gain
      | Some _ -> add (sum_for horizon gain) (affine (sum plan.(horizon - 1)))
    in
    { problem = maximize objective ~subject_to:[ for_all horizon limited ]
    ; holdings
    ; forecasts
    ; plan
    }
  ;;

  let problem t = t.problem

  let bind t ~holdings ~forecasts =
    if Array.length forecasts <> Array.length t.forecasts
    then
      invalid
        "Multi_period.bind: %d forecasts for %d periods"
        (Array.length forecasts)
        (Array.length t.forecasts);
    Cvx.bind t.holdings holdings
    :: Array.to_list (Array.map2 Cvx.bind t.forecasts forecasts)
  ;;

  let plan t sol = Array.map (Solution.value sol) t.plan
  let first_trade t sol = Solution.value sol (sub t.plan.(0) t.holdings)

  let shifted t sol =
    let last = Array.length t.plan - 1 in
    Solution.with_values
      sol
      (List.init (last + 1) (fun period ->
         t.plan.(period), Solution.value sol t.plan.(Stdlib.min last (period + 1))))
  ;;
end

module Estimate = struct
  (* A history with a row per period: at least [least] rows, all of one
     length, every entry finite. Returns the numbers of periods and assets. *)
  let checked name ~least r =
    let periods = Array.length r in
    if periods < least
    then invalid "Estimate.%s: %d periods, at least %d are needed" name periods least;
    let assets = Array.length r.(0) in
    if assets = 0 then invalid "Estimate.%s: no assets" name;
    Array.iteri
      (fun t row ->
         if Array.length row <> assets
         then
           invalid
             "Estimate.%s: period %d has %d returns for %d assets"
             name
             t
             (Array.length row)
             assets;
         Array.iteri
           (fun i v ->
              if not (Float.is_finite v)
              then
                invalid
                  "Estimate.%s: the return of asset %d in period %d is %g"
                  name
                  i
                  t
                  v)
           row)
      r;
    periods, assets
  ;;

  (* sum over the periods of weight_t * r_t *)
  let weighted_mean weights r assets =
    let m = Array.make assets 0.0 in
    Array.iteri
      (fun t row -> Array.iteri (fun i v -> m.(i) <- m.(i) +. (weights.(t) *. v)) row)
      r;
    m
  ;;

  (* The sum over the rows of row' row. Row by row and one triangle only: an
     entry at a time, each summed over all the rows, is several times slower,
     and it is the estimators' whole cost. *)
  let products rows assets =
    let total = Array.make_matrix assets assets 0.0 in
    Array.iter
      (fun (row : float array) ->
         for i = 0 to assets - 1 do
           let ri = row.(i)
           and into = total.(i) in
           for j = i to assets - 1 do
             into.(j) <- into.(j) +. (ri *. row.(j))
           done
         done)
      rows;
    for i = 0 to assets - 1 do
      for j = 0 to i - 1 do
        total.(i).(j) <- total.(j).(i)
      done
    done;
    total
  ;;

  (* The covariance as the rows sqrt weight_t * (r_t - mean): positive
     semidefinite by construction. With more periods than assets the product
     is formed, so that the factor has no more rows than there are assets. *)
  let weighted_covariance weights mean r assets =
    let rows =
      Array.mapi
        (fun t row ->
           let scale = Float.sqrt weights.(t) in
           Array.mapi (fun i v -> scale *. (v -. mean.(i))) row)
        r
    in
    if Array.length rows <= assets
    then Psd.of_factor rows
    else Psd.of_matrix (products rows assets)
  ;;

  let mean r =
    let periods, assets = checked "mean" ~least:1 r in
    weighted_mean (Array.make periods (1.0 /. float_of_int periods)) r assets
  ;;

  let covariance r =
    let periods, assets = checked "covariance" ~least:2 r in
    let t = float_of_int periods in
    weighted_covariance
      (Array.make periods (1.0 /. (t -. 1.0)))
      (weighted_mean (Array.make periods (1.0 /. t)) r assets)
      r
      assets
  ;;

  (* Weights that halve every [halflife] periods back from the last, summing
     to one. *)
  let decaying name ~halflife periods =
    if not (Float.is_finite halflife && halflife > 0.0)
    then invalid "Estimate.%s: half-life %g" name halflife;
    let decay = Float.pow 0.5 (1.0 /. halflife) in
    let raw =
      Array.init periods (fun t -> Float.pow decay (float_of_int (periods - 1 - t)))
    in
    let total = Array.fold_left ( +. ) 0.0 raw in
    Array.map (fun w -> w /. total) raw
  ;;

  let ewma_mean ~halflife r =
    let periods, assets = checked "ewma_mean" ~least:1 r in
    weighted_mean (decaying "ewma_mean" ~halflife periods) r assets
  ;;

  let ewma_covariance ~halflife r =
    let periods, assets = checked "ewma_covariance" ~least:2 r in
    let weights = decaying "ewma_covariance" ~halflife periods in
    weighted_covariance weights (weighted_mean weights r assets) r assets
  ;;

  (* The volatility that scales period [t] comes from the periods before it,
     so the first period has none and is left out of the correlation. *)
  let iewma ?(clip = 4.2) ~volatility_halflife ~correlation_halflife r =
    let name = "iewma" in
    let periods, assets = checked name ~least:2 r in
    if not (clip > 0.0) then invalid "Estimate.%s: clip %g" name clip;
    let decay =
      if Float.is_finite volatility_halflife && volatility_halflife > 0.0
      then Float.pow 0.5 (1.0 /. volatility_halflife)
      else invalid "Estimate.%s: half-life %g" name volatility_halflife
    in
    let squares = Array.make assets 0.0
    and weight = ref 0.0 in
    let add row =
      Array.iteri (fun i v -> squares.(i) <- (decay *. squares.(i)) +. (v *. v)) row;
      weight := (decay *. !weight) +. 1.0
    in
    add r.(0);
    let standardized =
      Array.init (periods - 1) (fun k ->
        let row = r.(k + 1) in
        let scaled =
          Array.mapi
            (fun i v ->
               let sigma = Float.sqrt (squares.(i) /. !weight) in
               if sigma > 0.0
               then Float.max (-.clip) (Float.min clip (v /. sigma))
               else 0.0)
            row
        in
        add row;
        scaled)
    in
    let weights = decaying name ~halflife:correlation_halflife (periods - 1) in
    let second =
      products
        (Array.mapi
           (fun k row -> Array.map (( *. ) (Float.sqrt weights.(k))) row)
           standardized)
        assets
    in
    let sigma =
      Array.mapi
        (fun i s ->
           if not (second.(i).(i) > 0.0)
           then invalid "Estimate.%s: asset %d does not move" name i;
           Float.sqrt (s /. !weight /. second.(i).(i)))
        squares
    in
    Psd.of_matrix
      (Array.mapi
         (fun i row -> Array.mapi (fun j v -> v *. (sigma.(i) *. sigma.(j))) row)
         second)
  ;;

  let shrink ~intensity sigma =
    if not (Float.is_finite intensity && intensity >= 0.0 && intensity <= 1.0)
    then invalid "Estimate.shrink: intensity %g" intensity;
    let m = Psd.to_matrix sigma in
    let n = Array.length m in
    let level = ref 0.0 in
    Array.iteri (fun i row -> level := !level +. (row.(i) /. float_of_int n)) m;
    Psd.of_matrix
      (Array.mapi
         (fun i row ->
            Array.mapi
              (fun j v ->
                 ((1.0 -. intensity) *. v) +. if i = j then intensity *. !level else 0.0)
              row)
         m)
  ;;

  (* Ledoit and Wolf (2004), as scikit-learn's ledoit_wolf_shrinkage computes
     it. With x the returns about their means and S = x'x / T: [error]
     estimates the squared error of S, [dispersion] is the squared distance
     of S from the target, both per asset, and the intensity is their ratio.
     The error is not negative and the ratio not above one but for rounding,
     which scikit-learn lets through below zero. *)
  let ledoit_wolf_intensity r =
    let periods, assets = checked "ledoit_wolf_intensity" ~least:2 r in
    if assets = 1
    then 0.0
    else (
      let t = float_of_int periods
      and n = float_of_int assets in
      let mean = weighted_mean (Array.make periods (1.0 /. t)) r assets in
      let x = Array.map (Array.mapi (fun i v -> v -. mean.(i))) r in
      let fourth =
        Array.fold_left
          (fun acc row ->
             let square = Array.fold_left (fun s v -> s +. (v *. v)) 0.0 row in
             acc +. (square *. square))
          0.0
          x
      in
      let sums = products x assets in
      let trace = ref 0.0
      and squares = ref 0.0 in
      for i = 0 to assets - 1 do
        for j = 0 to assets - 1 do
          let s = sums.(i).(j) /. t in
          if i = j then trace := !trace +. s;
          squares := !squares +. (s *. s)
        done
      done;
      let level = !trace /. n in
      let dispersion =
        (!squares -. (2.0 *. level *. !trace) +. (n *. level *. level)) /. n
      in
      let error = Float.min (((fourth /. t) -. !squares) /. (n *. t)) dispersion in
      if error = 0.0 then 0.0 else Float.max 0.0 (error /. dispersion))
  ;;

  (* Eigenvalues and eigenvectors of a symmetric matrix by Jacobi rotations:
     the columns of the second result. *)
  let eigen (m : float array array) =
    let n = Array.length m in
    let a = Array.map Array.copy m in
    let v = Array.init n (fun i -> Array.init n (fun j -> if i = j then 1.0 else 0.0)) in
    let off () =
      let acc = ref 0.0 in
      for i = 0 to n - 1 do
        for j = 0 to i - 1 do
          acc := !acc +. (a.(i).(j) *. a.(i).(j))
        done
      done;
      !acc
    in
    let size = Array.fold_left (Array.fold_left (fun s x -> s +. (x *. x))) 0.0 a in
    let sweeps = ref 0 in
    while off () > 1e-30 *. size && !sweeps < 100 do
      incr sweeps;
      for p = 0 to n - 2 do
        for q = p + 1 to n - 1 do
          if a.(p).(q) <> 0.0
          then (
            let theta = (a.(q).(q) -. a.(p).(p)) /. (2.0 *. a.(p).(q)) in
            let t =
              (if theta >= 0.0 then 1.0 else -1.0)
              /. (Float.abs theta +. Float.sqrt ((theta *. theta) +. 1.0))
            in
            let c = 1.0 /. Float.sqrt ((t *. t) +. 1.0) in
            let s = t *. c in
            for k = 0 to n - 1 do
              let akp = a.(k).(p)
              and akq = a.(k).(q) in
              a.(k).(p) <- (c *. akp) -. (s *. akq);
              a.(k).(q) <- (s *. akp) +. (c *. akq);
              let vkp = v.(k).(p)
              and vkq = v.(k).(q) in
              v.(k).(p) <- (c *. vkp) -. (s *. vkq);
              v.(k).(q) <- (s *. vkp) +. (c *. vkq)
            done;
            for k = 0 to n - 1 do
              let apk = a.(p).(k)
              and aqk = a.(q).(k) in
              a.(p).(k) <- (c *. apk) -. (s *. aqk);
              a.(q).(k) <- (s *. apk) +. (c *. aqk)
            done)
        done
      done
    done;
    Array.init n (fun i -> a.(i).(i)), v
  ;;

  type factor_model =
    { loadings : float array array
    ; factor_cov : Psd.t
    ; specific : float array
    }

  (* The [k] largest eigenvalues of a positive semidefinite matrix, largest
     first, each with its vector.

     For a few of many, the whole decomposition is wasted work. A block of
     [k + 8] vectors is multiplied by the matrix and made orthonormal again,
     over and over, which turns it towards the leading vectors; the matrix
     seen from within the block is small, and its decomposition gives the
     estimates and, with one more product, how far each is from exact. If
     that does not settle, which happens when the eigenvalues past the block
     are not much smaller than the ones wanted, the whole decomposition is
     done after all. *)
  let leading (m : float array array) k =
    let n = Array.length m in
    let sorted values vector count =
      let order = Array.init (Array.length values) Fun.id in
      Array.sort (fun i j -> Float.compare values.(j) values.(i)) order;
      Array.init count (fun a -> values.(order.(a)), vector order.(a))
    in
    let whole () =
      let values, vectors = eigen m in
      sorted values (fun column -> Array.init n (fun i -> vectors.(i).(column))) k
    in
    let block = k + 8 in
    if 2 * block >= n
    then whole ()
    else (
      let inner (a : float array) (b : float array) =
        let acc = ref 0.0 in
        for i = 0 to n - 1 do
          acc := !acc +. (a.(i) *. b.(i))
        done;
        !acc
      in
      let state = ref 1 in
      let q =
        Array.init block (fun _ ->
          Array.init n (fun _ ->
            state := ((!state * 1103515245) + 12345) land 0x3fffffff;
            (float_of_int !state /. 1073741824.0) -. 0.5))
      in
      (* Gram-Schmidt, twice over for the rounding. False if a vector
         vanishes. *)
      let orthonormal () =
        let sound = ref true in
        Array.iteri
          (fun a column ->
             for _ = 1 to 2 do
               for b = 0 to a - 1 do
                 let along = inner column q.(b) in
                 for i = 0 to n - 1 do
                   column.(i) <- column.(i) -. (along *. q.(b).(i))
                 done
               done
             done;
             let length = Float.sqrt (inner column column) in
             if length > 0.0
             then
               for i = 0 to n - 1 do
                 column.(i) <- column.(i) /. length
               done
             else sound := false)
          q;
        !sound
      in
      let rec turn count =
        if count > 300 || not (orthonormal ())
        then whole ()
        else (
          let image =
            Array.map (fun column -> Array.map (fun row -> inner row column) m) q
          in
          let within = Array.map (fun a -> Array.map (inner a) image) q in
          let values, vectors = eigen within in
          let combined columns j =
            Array.init n (fun i ->
              let acc = ref 0.0 in
              Array.iteri
                (fun a (column : float array) ->
                   acc := !acc +. (column.(i) *. vectors.(a).(j)))
                columns;
              !acc)
          in
          let found = sorted values (fun j -> j) k in
          let largest = Float.abs (fst found.(0)) in
          let pairs =
            Array.map (fun (value, j) -> value, combined q j, combined image j) found
          in
          let settled =
            Array.for_all
              (fun (value, vector, mapped) ->
                 let off = ref 0.0 in
                 for i = 0 to n - 1 do
                   let d = mapped.(i) -. (value *. vector.(i)) in
                   off := !off +. (d *. d)
                 done;
                 Float.sqrt !off <= 1e-12 *. largest)
              pairs
          in
          if settled
          then Array.map (fun (value, vector, _) -> value, vector) pairs
          else (
            Array.iteri (fun a column -> q.(a) <- column) image;
            turn (count + 1)))
      in
      turn 0)
  ;;

  let factor_model ~factors sigma =
    let m = Psd.to_matrix sigma in
    let n = Array.length m in
    if factors < 1 || factors > n
    then invalid "Estimate.factor_model: %d factors for %d assets" factors n;
    let found = leading m factors in
    let loadings =
      Array.init n (fun i -> Array.map (fun (_, vector) -> vector.(i)) found)
    in
    let variances = Array.map (fun (value, _) -> Float.max 0.0 value) found in
    { loadings
    ; (* Diagonal, and given as such: a factorization would drop a variance far
         below the largest. *)
      factor_cov = Psd.of_factor ~diag:variances [| Array.make factors 0.0 |]
    ; specific =
        Array.init n (fun i ->
          let explained = ref 0.0 in
          Array.iteri
            (fun a variance ->
               explained
               := !explained +. (loadings.(i).(a) *. loadings.(i).(a) *. variance))
            variances;
          Float.max 0.0 (m.(i).(i) -. !explained))
    }
  ;;

  let inner a b =
    let acc = ref 0.0 in
    Array.iteri (fun i x -> acc := !acc +. (x *. b.(i))) a;
    !acc
  ;;

  (* A vector of [n] finite numbers. *)
  let vector name what n v =
    if Array.length v <> n
    then
      invalid "Estimate.%s: %s has %d entries for %d assets" name what (Array.length v) n;
    Array.iteri
      (fun i x ->
         if not (Float.is_finite x)
         then invalid "Estimate.%s: entry %d of %s is %g" name i what x)
      v
  ;;

  (* The lower triangle L with m = L L', or None where m is not positive
     definite to twelve digits. *)
  let cholesky (m : float array array) =
    let n = Array.length m in
    let lower = Array.make_matrix n n 0.0 in
    let largest = ref 0.0 in
    Array.iteri (fun a row -> largest := Float.max !largest row.(a)) m;
    let sound = ref true in
    for a = 0 to n - 1 do
      for b = 0 to a do
        if !sound
        then (
          let acc = ref m.(a).(b) in
          for c = 0 to b - 1 do
            acc := !acc -. (lower.(a).(c) *. lower.(b).(c))
          done;
          if a < b || a > b
          then lower.(a).(b) <- !acc /. lower.(b).(b)
          else if !acc > 1e-12 *. !largest
          then lower.(a).(a) <- Float.sqrt !acc
          else sound := false)
      done
    done;
    if !sound then Some lower else None
  ;;

  (* L y = b *)
  let forward (lower : float array array) (b : float array) =
    let n = Array.length b in
    let y = Array.make n 0.0 in
    for a = 0 to n - 1 do
      let acc = ref b.(a) in
      for c = 0 to a - 1 do
        acc := !acc -. (lower.(a).(c) *. y.(c))
      done;
      y.(a) <- !acc /. lower.(a).(a)
    done;
    y
  ;;

  (* L L' x = b *)
  let solve lower b =
    let n = Array.length b in
    let x = forward lower b in
    for a = n - 1 downto 0 do
      for c = a + 1 to n - 1 do
        x.(a) <- x.(a) -. (lower.(c).(a) *. x.(c))
      done;
      x.(a) <- x.(a) /. lower.(a).(a)
    done;
    x
  ;;

  (* x' m^-1 x, with m = L L' *)
  let distance lower x =
    let y = forward lower x in
    inner y y
  ;;

  let largest_change (a : float array array) (b : float array array) =
    let most = ref 0.0 in
    Array.iteri
      (fun i row ->
         Array.iteri (fun j v -> most := Float.max !most (Float.abs (v -. b.(i).(j)))) row)
      a;
    !most
  ;;

  let largest_diagonal (m : float array array) =
    let most = ref 0.0 in
    Array.iteri (fun i row -> most := Float.max !most row.(i)) m;
    !most
  ;;

  (* Each of the iterations below settles at a linear rate; one that has
     not after this many steps is not going to. *)
  let steps = 10_000

  let unsettled name =
    failwith (Printf.sprintf "Estimate.%s: no fixed point in %d iterations" name steps)
  ;;

  (* The point with the least total distance to the observations, by
     Weiszfeld's iteration: the mean of the observations, each weighted by
     one over its distance from the last point. *)
  let spatial_median r =
    let name = "spatial_median" in
    let periods, assets = checked name ~least:1 r in
    let length (x : float array) (m : float array) =
      let acc = ref 0.0 in
      Array.iteri (fun i v -> acc := !acc +. ((v -. m.(i)) *. (v -. m.(i)))) x;
      Float.sqrt !acc
    in
    let start =
      weighted_mean (Array.make periods (1.0 /. float_of_int periods)) r assets
    in
    let spread =
      Array.fold_left (fun acc row -> Float.max acc (length row start)) 0.0 r
    in
    if spread = 0.0
    then start
    else (
      (* An observation at the point itself would weigh without bound. *)
      let nearest = 1e-12 *. spread in
      let rec go m count =
        if count > steps then unsettled name;
        let weights = Array.map (fun row -> 1.0 /. Float.max nearest (length row m)) r in
        let total = Array.fold_left ( +. ) 0.0 weights in
        let next = weighted_mean (Array.map (fun w -> w /. total) weights) r assets in
        if length next m <= 1e-14 *. spread then next else go next (count + 1)
      in
      go start 0)
  ;;

  let centered (r : float array array) (center : float array) =
    Array.map (Array.mapi (fun i v -> v -. center.(i))) r
  ;;

  let scaled_products weights rows assets =
    products
      (Array.mapi
         (fun t row -> Array.map (fun v -> Float.sqrt weights.(t) *. v) row)
         rows)
      assets
  ;;

  let share name shrinkage =
    if not (shrinkage >= 0.0 && shrinkage <= 1.0)
    then invalid "Estimate.%s: a shrinkage of %g, it is from 0 to 1" name shrinkage
  ;;

  let student_t ?(nu = 4.0) ?(shrinkage = 0.0) r =
    let name = "student_t" in
    let periods, assets = checked name ~least:2 r in
    if not (Float.is_finite nu && nu > 2.0)
    then invalid "Estimate.%s: %g degrees of freedom, more than 2 are needed" name nu;
    share name shrinkage;
    if shrinkage = 0.0 && periods < assets + 2
    then
      invalid
        "Estimate.%s: %d periods for %d assets, at least %d are needed"
        name
        periods
        assets
        (assets + 2);
    let t = float_of_int periods
    and n = float_of_int assets in
    let factor name scatter =
      match cholesky scatter with
      | Some lower -> lower
      | None -> invalid "Estimate.%s: some returns are combinations of the others" name
    in
    let weights lower x =
      Array.map (fun row -> (nu +. n) /. (nu +. distance lower row)) x
    in
    let start = weighted_mean (Array.make periods (1.0 /. t)) r assets in
    let sample =
      Array.map (Array.map (fun v -> v /. t)) (products (centered r start) assets)
    in
    (* The scatter is drawn to this on the diagonal: as a covariance, the
       mean of the sample variances. *)
    let level =
      let trace = ref 0.0 in
      Array.iteri (fun i row -> trace := !trace +. row.(i)) sample;
      !trace /. n *. (nu -. 2.0) /. nu
    in
    let shrunk scatter =
      if shrinkage = 0.0
      then scatter
      else
        Array.mapi
          (fun i row ->
             Array.mapi
               (fun j v ->
                  ((1.0 -. shrinkage) *. v) +. if i = j then shrinkage *. level else 0.0)
               row)
          scatter
    in
    let scatter0 = shrunk sample in
    (* Palomar (3.8): the mean with the weights of the last mean and scatter,
       then the scatter with the weights of the new mean and the last
       scatter. The scatter is divided by the sum of the weights where the
       book has the number of periods. The fixed point is the same, since
       the weights there have mean one (multiply (3.6) by the inverse of
       the scatter and take the trace), and it is reached in tens of steps
       where the other takes hundreds.

       With shrinkage the scatter is [(1 - rho) S + rho level I], for [S] the
       weighted scatter of the book, divided by the number of periods: the
       weights no longer have mean one. It is where the likelihood with the
       penalty [rho / (1 - rho) (log det Sigma + level tr (inverse Sigma))]
       per period is stationary. *)
    let rec go mean scatter count =
      if count > steps then unsettled name;
      let lower = factor name scatter in
      let w = weights lower (centered r mean) in
      let total = Array.fold_left ( +. ) 0.0 w in
      let mean' = weighted_mean (Array.map (fun v -> v /. total) w) r assets in
      let x = centered r mean' in
      let w = weights lower x in
      let total = if shrinkage = 0.0 then Array.fold_left ( +. ) 0.0 w else t in
      let scatter' =
        shrunk (scaled_products (Array.map (fun v -> v /. total) w) x assets)
      in
      let size = largest_diagonal scatter' in
      let moved = ref 0.0 in
      Array.iteri (fun i v -> moved := Float.max !moved (Float.abs (v -. mean.(i)))) mean';
      if
        largest_change scatter' scatter <= 1e-13 *. size
        && !moved <= 1e-13 *. Float.sqrt size
      then mean', scatter'
      else go mean' scatter' (count + 1)
    in
    let mean, scatter = go start scatter0 0 in
    let to_covariance = nu /. (nu -. 2.0) in
    mean, Psd.of_matrix (Array.map (Array.map (fun v -> v *. to_covariance)) scatter)
  ;;

  (* The periods' returns from the center, without those at it: an
     observation at the center has no direction. *)
  let directions name ?center r assets =
    let center =
      match center with
      | Some c ->
        vector name "the center" assets c;
        c
      | None -> spatial_median r
    in
    Array.of_list
      (List.filter (Array.exists (fun v -> v <> 0.0)) (Array.to_list (centered r center)))
  ;;

  let tyler ?center ?variances ?(shrinkage = 0.0) r =
    let name = "tyler" in
    let _, assets = checked name ~least:1 r in
    share name shrinkage;
    Option.iter
      (fun v ->
         vector name "the variances" assets v;
         Array.iteri
           (fun i x ->
              if not (x > 0.0) then invalid "Estimate.%s: variance %d is %g" name i x)
           v)
      variances;
    let x = directions name ?center r assets in
    let periods = Array.length x in
    if shrinkage = 0.0 && periods <= assets
    then
      invalid
        "Estimate.%s: %d periods away from the center for %d assets, more than %d \
         are          needed"
        name
        periods
        assets
        assets;
    let n = float_of_int assets in
    (* With shrinkage this is (8) and (9) of Chen, Wiesel and Hero (2011). *)
    let kept = (1.0 -. shrinkage) *. n /. Float.max 1.0 (float_of_int periods) in
    let rec go shape count =
      if count > steps then unsettled name;
      let lower =
        match cholesky shape with
        | Some lower -> lower
        | None -> invalid "Estimate.%s: some returns are combinations of the others" name
      in
      let w = Array.map (fun row -> 1.0 /. distance lower row) x in
      let next = scaled_products w x assets in
      if shrinkage > 0.0
      then
        Array.iteri
          (fun i row ->
             Array.iteri
               (fun j v -> row.(j) <- ((kept *. v) +. if i = j then shrinkage else 0.0))
               row)
          next;
      let trace = ref 0.0 in
      Array.iteri (fun i row -> trace := !trace +. row.(i)) next;
      let next = Array.map (Array.map (fun v -> v *. n /. !trace)) next in
      if largest_change next shape <= 1e-12 then next else go next (count + 1)
    in
    let shape =
      go
        (Array.init assets (fun i ->
           Array.init assets (fun j -> if i = j then 1.0 else 0.0)))
        0
    in
    let scale =
      match variances with
      | None -> 1.0
      | Some v ->
        Array.fold_left ( +. ) 0.0 (Array.mapi (fun i x -> x /. shape.(i).(i)) v) /. n
    in
    Psd.of_matrix (Array.map (Array.map (fun v -> v *. scale)) shape)
  ;;

  (* (13) of Chen, Wiesel and Hero (2011), with their (14) for the matrix:
     the covariance of the directions, of trace [assets]. It is 1 when the
     trace of its square is [assets], the least there is, and less above. *)
  let tyler_shrinkage ?center r =
    let name = "tyler_shrinkage" in
    let _, assets = checked name ~least:1 r in
    let x = directions name ?center r assets in
    let periods = Array.length x in
    if periods = 0 then invalid "Estimate.%s: every period is at the center" name;
    let p = float_of_int assets
    and n = float_of_int periods in
    let unit =
      Array.map
        (fun row ->
           let length = Float.sqrt (inner row row) in
           Array.map (fun v -> v /. length) row)
        x
    in
    let squares = ref 0.0 in
    Array.iter
      (Array.iter (fun v -> squares := !squares +. (v *. p /. n *. (v *. p /. n))))
      (products unit assets);
    ((p *. p) +. ((1.0 -. (2.0 /. p)) *. !squares))
    /. ((p *. p)
        -. (n *. p)
        -. (2.0 *. n)
        +. ((n +. 1.0 +. (2.0 *. (n -. 1.0) /. p)) *. !squares))
  ;;

  (* [rows] rows of [columns] finite numbers. *)
  let table name what ~rows ~columns (m : float array array) =
    if Array.length m <> rows
    then
      invalid
        "Estimate.%s: %s have %d rows, %d are needed"
        name
        what
        (Array.length m)
        rows;
    Array.iteri
      (fun a row ->
         if Array.length row <> columns || columns = 0
         then
           invalid
             "Estimate.%s: row %d of %s has %d entries, row 0 has %d"
             name
             a
             what
             (Array.length row)
             columns;
         Array.iteri
           (fun b v ->
              if not (Float.is_finite v)
              then invalid "Estimate.%s: entry %d of row %d of %s is %g" name b a what v)
           row)
      m
  ;;

  let column (m : float array array) k = Array.map (fun row -> row.(k)) m

  (* The variance of each column about its mean. *)
  let column_variances (m : float array array) columns =
    let rows = float_of_int (Array.length m) in
    Array.init columns (fun k ->
      let c = column m k in
      let mean = Array.fold_left ( +. ) 0.0 c /. rows in
      Array.fold_left (fun acc v -> acc +. ((v -. mean) *. (v -. mean))) 0.0 c
      /. (rows -. 1.0))
  ;;

  let macroeconomic_factor_model ~factors r =
    let name = "macroeconomic_factor_model" in
    let periods, assets = checked name ~least:2 r in
    let count = if Array.length factors = 0 then 0 else Array.length factors.(0) in
    table name "the factors" ~rows:periods ~columns:count factors;
    if periods < count + 2
    then
      invalid
        "Estimate.%s: %d periods for %d factors, at least %d are needed"
        name
        periods
        count
        (count + 2);
    let even = Array.make periods (1.0 /. float_of_int periods) in
    let f = centered factors (weighted_mean even factors count)
    and x = centered r (weighted_mean even r assets) in
    let gram = products f count in
    let lower =
      match cholesky gram with
      | Some lower -> lower
      | None -> invalid "Estimate.%s: a factor is a combination of the others" name
    in
    let loadings =
      Array.init assets (fun i ->
        let xi = column x i in
        solve lower (Array.init count (fun k -> inner (column f k) xi)))
    in
    let residuals =
      Array.mapi
        (fun t row -> Array.mapi (fun i v -> v -. inner loadings.(i) f.(t)) row)
        x
    in
    let scale = 1.0 /. float_of_int (periods - 1) in
    { loadings
    ; factor_cov = Psd.of_matrix (Array.map (Array.map (fun v -> v *. scale)) gram)
    ; specific = column_variances residuals assets
    }
  ;;

  let fundamental_factor_model ~loadings r =
    let name = "fundamental_factor_model" in
    let periods, assets = checked name ~least:2 r in
    let count = if Array.length loadings = 0 then 0 else Array.length loadings.(0) in
    table name "the loadings" ~rows:assets ~columns:count loadings;
    let lower =
      match cholesky (products loadings count) with
      | Some lower -> lower
      | None -> invalid "Estimate.%s: a loading is a combination of the others" name
    in
    (* Each period's factors: the least-squares fit of its returns to the
       loadings. *)
    let factors =
      Array.map
        (fun row ->
           solve lower (Array.init count (fun k -> inner (column loadings k) row)))
        r
    in
    let residuals =
      Array.mapi
        (fun t row -> Array.mapi (fun i v -> v -. inner loadings.(i) factors.(t)) row)
        r
    in
    let even = Array.make periods (1.0 /. float_of_int periods) in
    let f = centered factors (weighted_mean even factors count) in
    let scale = 1.0 /. float_of_int (periods - 1) in
    { loadings = Array.map Array.copy loadings
    ; factor_cov =
        Psd.of_matrix (Array.map (Array.map (fun v -> v *. scale)) (products f count))
    ; specific = column_variances residuals assets
    }
  ;;

  let implied_returns ~risk_aversion ~market sigma =
    if not (Float.is_finite risk_aversion)
    then invalid "Estimate.implied_returns: risk aversion %g" risk_aversion;
    let m = Psd.to_matrix sigma in
    vector "implied_returns" "the market" (Array.length m) market;
    Array.map (fun row -> risk_aversion *. inner row market) m
  ;;

  type posterior =
    { mean : float array
    ; covariance : Psd.t
    }

  let black_litterman ?(tau = 0.05) ?uncertainty ~prior ~views ~targets sigma =
    let name = "black_litterman" in
    if not (Float.is_finite tau && tau > 0.0) then invalid "Estimate.%s: tau %g" name tau;
    let s = Psd.to_matrix sigma in
    let n = Array.length s in
    let k = Array.length views in
    vector name "the prior" n prior;
    Array.iteri (fun a view -> vector name (Printf.sprintf "view %d" a) n view) views;
    if Array.length targets <> k
    then invalid "Estimate.%s: %d targets for %d views" name (Array.length targets) k;
    Array.iteri
      (fun a q ->
         if not (Float.is_finite q) then invalid "Estimate.%s: target %d is %g" name a q)
      targets;
    (* tau Sigma P', one row per asset and one column per view *)
    let spread =
      Array.init n (fun i -> Array.map (fun view -> tau *. inner s.(i) view) views)
    in
    let column a = Array.init n (fun i -> spread.(i).(a)) in
    (* P tau Sigma P' + Omega, the variance of what the views are about plus
       that of the views themselves *)
    let total =
      let prior_part = Array.init k (fun a -> Array.map (inner (column a)) views) in
      match uncertainty with
      | None ->
        Array.mapi
          (fun a row -> Array.mapi (fun b v -> if a = b then 2.0 *. v else v) row)
          prior_part
      | Some omega ->
        if Psd.dim omega <> k
        then
          invalid
            "Estimate.%s: an uncertainty of size %d for %d views"
            name
            (Psd.dim omega)
            k;
        let omega = Psd.to_matrix omega in
        Array.mapi
          (fun a row -> Array.mapi (fun b v -> v +. omega.(a).(b)) row)
          prior_part
    in
    (* Cholesky: total = L L' *)
    let lower = Array.make_matrix k k 0.0 in
    let largest = ref 0.0 in
    Array.iteri (fun a row -> largest := Float.max !largest row.(a)) total;
    for a = 0 to k - 1 do
      for b = 0 to a do
        let acc = ref total.(a).(b) in
        for c = 0 to b - 1 do
          acc := !acc -. (lower.(a).(c) *. lower.(b).(c))
        done;
        if a = b
        then (
          if not (!acc > 1e-12 *. !largest)
          then
            invalid
              "Estimate.%s: view %d says nothing the views before it do not, or is \
               about                nothing, and is held with certainty"
              name
              a;
          lower.(a).(a) <- Float.sqrt !acc)
        else lower.(a).(b) <- !acc /. lower.(b).(b)
      done
    done;
    (* L y = b *)
    let forward b =
      let y = Array.make k 0.0 in
      for a = 0 to k - 1 do
        let acc = ref b.(a) in
        for c = 0 to a - 1 do
          acc := !acc -. (lower.(a).(c) *. y.(c))
        done;
        y.(a) <- !acc /. lower.(a).(a)
      done;
      y
    in
    (* one row per asset: L^-1 applied to that asset's row of the spread *)
    let reduced = Array.map forward spread in
    let surprise =
      forward (Array.mapi (fun a view -> targets.(a) -. inner view prior) views)
    in
    { mean = Array.mapi (fun i p -> p +. inner reduced.(i) surprise) prior
    ; covariance =
        Psd.of_matrix
          (Array.init n (fun i ->
             Array.init n (fun j ->
               ((1.0 +. tau) *. s.(i).(j)) -. inner reduced.(i) reduced.(j))))
    }
  ;;
end

module Combination = struct
  (* The lower triangle L with L L' the inverse of the covariance. *)
  type whitener = float array array

  let inverse_of_lower (lower : float array array) =
    let n = Array.length lower in
    let inverse = Array.make_matrix n n 0.0 in
    for j = 0 to n - 1 do
      let unit = Array.make n 0.0 in
      unit.(j) <- 1.0;
      Array.iteri (fun i v -> inverse.(i).(j) <- v) (Estimate.forward lower unit)
    done;
    inverse
  ;;

  let whitener sigma =
    let fail () =
      invalid "Combination.whitener: the covariance is not positive definite"
    in
    match Estimate.cholesky (Psd.to_matrix sigma) with
    | None -> fail ()
    | Some lower ->
      (* With sigma = C C', its inverse is M' M for M the inverse of C. *)
      (match
         Estimate.cholesky
           (Estimate.products (inverse_of_lower lower) (Array.length lower))
       with
       | None -> fail ()
       | Some whitener -> whitener)
  ;;

  (* L' r *)
  let whitened name (lower : whitener) (r : float array) =
    let n = Array.length lower in
    if Array.length r <> n
    then invalid "Combination.%s: %d returns for %d assets" name (Array.length r) n;
    let out = Array.make n 0.0 in
    Array.iteri
      (fun a x ->
         if not (Float.is_finite x) then invalid "Combination.%s: a return of %g" name x;
         for c = 0 to a do
           out.(c) <- out.(c) +. (lower.(a).(c) *. x)
         done)
      r;
    out
  ;;

  let constant n = -.float_of_int n /. 2.0 *. Float.log (2.0 *. Float.pi)

  let log_likelihood (lower : whitener) r =
    let z = whitened "log_likelihood" lower r in
    let total = ref (constant (Array.length r)) in
    Array.iteri
      (fun i x -> total := !total +. Float.log lower.(i).(i) -. (x *. x /. 2.0))
      z;
    !total
  ;;

  type t =
    { problem : Problem.t
    ; weights : Solution.t -> float array
    }

  (* In the weights pi the diagonal of the combined whitener is linear, and
     so is the whitened return: a row of [diagonals] and of [whitened] for
     each period and asset. *)
  let weights (periods : (whitener array * float array) array) =
    let name = "weights" in
    if Array.length periods = 0 then invalid "Combination.%s: no period" name;
    let count = Array.length (fst periods.(0)) in
    if count = 0 then invalid "Combination.%s: no predictor" name;
    let n = Array.length (fst periods.(0)).(0) in
    let rows f =
      Array.concat
        (Array.to_list
           (Array.mapi
              (fun j (whiteners, r) ->
                 if Array.length whiteners <> count
                 then
                   invalid
                     "Combination.%s: period %d has %d predictors, the first has %d"
                     name
                     j
                     (Array.length whiteners)
                     count;
                 let columns = Array.map (fun l -> f l r) whiteners in
                 Array.init n (fun i -> Array.map (fun column -> column.(i)) columns))
              periods))
    in
    let whitened =
      rows (fun (l : whitener) r ->
        if Array.length l <> n
        then
          invalid
            "Combination.%s: predictors for %d and for %d assets"
            name
            n
            (Array.length l);
        whitened name l r)
    and diagonals = rows (fun l _ -> Array.mapi (fun i row -> row.(i)) l) in
    let pi = var count in
    let per_period = 1.0 /. float_of_int (Array.length periods) in
    let problem =
      maximize
        (add
           (const (constant n))
           (sub
              (scale_nonneg (nonneg per_period) (sum (log (mul (mat diagonals) pi))))
              (scale_nonneg
                 (nonneg (per_period /. 2.0))
                 (quad_form pi (Psd.of_factor whitened)))))
        ~subject_to:[ Limit.budget pi; Limit.long_only pi ]
    in
    let weights sol =
      let raw = Array.map (Float.max 0.0) (Solution.value sol pi) in
      let total = Array.fold_left ( +. ) 0.0 raw in
      Array.map (fun x -> x /. total) raw
    in
    { problem; weights }
  ;;

  let covariance pi (whiteners : whitener array) =
    let name = "covariance" in
    if Array.length pi <> Array.length whiteners || Array.length pi = 0
    then
      invalid
        "Combination.%s: %d weights for %d predictors"
        name
        (Array.length pi)
        (Array.length whiteners);
    Array.iteri
      (fun k x ->
         if not (Float.is_finite x && x >= 0.0)
         then invalid "Combination.%s: weight %d is %g" name k x)
      pi;
    let total = Array.fold_left ( +. ) 0.0 pi in
    if Float.abs (total -. 1.0) > 1e-6
    then invalid "Combination.%s: the weights sum to %g" name total;
    let n = Array.length whiteners.(0) in
    let combined = Array.make_matrix n n 0.0 in
    Array.iteri
      (fun k (l : whitener) ->
         if Array.length l <> n
         then
           invalid
             "Combination.%s: predictors for %d and for %d assets"
             name
             n
             (Array.length l);
         for a = 0 to n - 1 do
           for c = 0 to a do
             combined.(a).(c) <- combined.(a).(c) +. (pi.(k) *. l.(a).(c))
           done
         done)
      whiteners;
    Psd.of_factor (inverse_of_lower combined)
  ;;
end

module Shares = struct
  (* The weights of a holding, [shares * price / value], must give the
     holding back, so a count within rounding of a whole number is that
     number. Any other count is cut towards zero. *)
  let of_weights ~value ~prices weights =
    let name = "Shares.of_weights" in
    if not (Float.is_finite value && value > 0.0)
    then invalid "%s: a value of %g" name value;
    if Array.length weights <> Array.length prices
    then
      invalid
        "%s: %d weights for %d prices"
        name
        (Array.length weights)
        (Array.length prices);
    Array.mapi
      (fun i w ->
         let price = prices.(i) in
         if not (Float.is_finite price && price > 0.0)
         then invalid "%s: the price of asset %d is %g" name i price;
         if not (Float.is_finite w)
         then invalid "%s: the weight of asset %d is %g" name i w;
         let exact = w *. value /. price in
         let near = Float.round exact in
         if Float.abs (exact -. near) <= 1e-10 *. Float.max 1.0 (Float.abs near)
         then int_of_float near
         else int_of_float (Float.trunc exact))
      weights
  ;;
end

module Backtest = struct
  type step =
    { weights : float array
    ; trades : float array
    ; cost : float
    ; return : float
    ; value : float
    }

  let run ?(cost = fun _ -> 0.0) ~initial ~policy returns =
    let periods = Array.length returns in
    if periods = 0 then invalid "Backtest.run: no periods";
    let assets = Array.length initial in
    Array.iteri
      (fun i w ->
         if not (Float.is_finite w)
         then invalid "Backtest.run: the initial weight of asset %d is %g" i w)
      initial;
    Array.iteri
      (fun t row ->
         if Array.length row <> assets
         then
           invalid
             "Backtest.run: period %d has %d returns for %d assets"
             t
             (Array.length row)
             assets;
         Array.iteri
           (fun i r ->
              if not (Float.is_finite r && r >= -1.0)
              then invalid "Backtest.run: the return of asset %d in period %d is %g" i t r)
           row)
      returns;
    let rec go t holdings value peak steps =
      if t = periods || value <= 0.0
      then Array.of_list (List.rev steps)
      else (
        let peak = Float.max peak value in
        let weights =
          policy
            ~history:(Array.sub returns 0 t)
            ~holdings:(Array.copy holdings)
            ~drawdown:(1.0 -. (value /. peak))
        in
        if Array.length weights <> assets
        then
          invalid
            "Backtest.run: the policy gave %d weights for %d assets in period %d"
            (Array.length weights)
            assets
            t;
        Array.iteri
          (fun i w ->
             if not (Float.is_finite w)
             then
               invalid "Backtest.run: the policy gave %g for asset %d in period %d" w i t)
          weights;
        let trades = Array.mapi (fun i w -> w -. holdings.(i)) weights in
        let paid = cost trades in
        if not (Float.is_finite paid && paid >= 0.0)
        then invalid "Backtest.run: a cost of %g in period %d" paid t;
        let gained = ref 0.0 in
        Array.iteri (fun i w -> gained := !gained +. (w *. returns.(t).(i))) weights;
        let earned = !gained -. paid in
        let growth = 1.0 +. earned in
        let value = Float.max 0.0 (value *. growth) in
        (* The cost is taken from every position in proportion, so the
           weights are what the returns alone made of them. *)
        let drifted =
          if growth > 0.0 && 1.0 +. !gained > 0.0
          then
            Array.mapi
              (fun i w -> w *. (1.0 +. returns.(t).(i)) /. (1.0 +. !gained))
              weights
          else weights
        in
        go
          (t + 1)
          drifted
          value
          peak
          ({ weights; trades; cost = paid; return = Float.max (-1.0) earned; value }
           :: steps))
    in
    go 0 (Array.copy initial) 1.0 1.0 []
  ;;

  type account_step =
    { step : step
    ; shares : int array
    ; orders : int array
    ; fees : float
    ; cash : float
    }

  let run_shares ?(fee = fun ~asset:_ ~value:_ -> 0.0) ~cash ~policy prices =
    let name = "Backtest.run_shares" in
    let rows = Array.length prices in
    if rows < 2 then invalid "%s: %d rows of prices" name rows;
    if not (Float.is_finite cash && cash > 0.0) then invalid "%s: cash of %g" name cash;
    let assets = Array.length prices.(0) in
    Array.iteri
      (fun t row ->
         if Array.length row <> assets
         then
           invalid
             "%s: row %d has %d prices for %d assets"
             name
             t
             (Array.length row)
             assets;
         Array.iteri
           (fun i p ->
              if not (Float.is_finite p && p > 0.0)
              then invalid "%s: the price of asset %d in row %d is %g" name i t p)
           row)
      prices;
    let returns =
      Array.init (rows - 1) (fun t ->
        Array.mapi (fun i p -> (prices.(t + 1).(i) /. p) -. 1.0) prices.(t))
    in
    let worth price shares money =
      let total = ref money in
      Array.iteri (fun i s -> total := !total +. (float_of_int s *. price.(i))) shares;
      !total
    in
    let rec go t shares money peak steps =
      let price = prices.(t) in
      let value = worth price shares money in
      if t = rows - 1 || value <= 0.0
      then Array.of_list (List.rev steps)
      else (
        let peak = Float.max peak value in
        let holdings =
          Array.mapi (fun i s -> float_of_int s *. price.(i) /. value) shares
        in
        let weights =
          policy
            ~history:(Array.sub returns 0 t)
            ~holdings:(Array.copy holdings)
            ~drawdown:(1.0 -. (value /. peak))
        in
        if Array.length weights <> assets
        then
          invalid
            "%s: the policy gave %d weights for %d assets in period %d"
            name
            (Array.length weights)
            assets
            t;
        let target = Shares.of_weights ~value ~prices:price weights in
        let orders = Array.mapi (fun i s -> s - shares.(i)) target in
        let fees = ref 0.0
        and spent = ref 0.0 in
        Array.iteri
          (fun i order ->
             if order <> 0
             then (
               let traded = float_of_int order *. price.(i) in
               let paid = fee ~asset:i ~value:(Float.abs traded) in
               if not (Float.is_finite paid && paid >= 0.0)
               then invalid "%s: a fee of %g for asset %d in period %d" name paid i t;
               fees := !fees +. paid;
               spent := !spent +. traded))
          orders;
        let after = value -. !fees in
        if after <= 0.0
        then
          invalid "%s: fees of %g for an account worth %g in period %d" name !fees value t;
        let money = money -. !spent -. !fees in
        let held = Array.mapi (fun i s -> float_of_int s *. price.(i) /. after) target in
        let next = worth prices.(t + 1) target money in
        let step =
          { weights = held
          ; trades = Array.mapi (fun i w -> w -. holdings.(i)) held
          ; cost = !fees /. value
          ; return = Float.max (-1.0) ((next /. value) -. 1.0)
          ; value = Float.max 0.0 next /. cash
          }
        in
        go
          (t + 1)
          target
          money
          peak
          ({ step; shares = target; orders; fees = !fees; cash = money } :: steps))
    in
    go 0 (Array.make assets 0) cash cash []
  ;;

  type summary =
    { total_return : float
    ; mean_return : float
    ; volatility : float
    ; sharpe : float
    ; max_drawdown : float
    ; turnover : float
    ; costs : float
    }

  let summary ?(periods_per_year = 1.0) steps =
    let n = Array.length steps in
    if n = 0 then invalid "Backtest.summary: no steps";
    let count = float_of_int n in
    let mean f = Array.fold_left (fun s step -> s +. f step) 0.0 steps /. count in
    let mean_return = mean (fun s -> s.return) in
    let volatility =
      if n < 2
      then 0.0
      else
        Float.sqrt
          (Array.fold_left
             (fun s step -> s +. Float.pow (step.return -. mean_return) 2.0)
             0.0
             steps
           /. (count -. 1.0))
    in
    let peak = ref 1.0
    and fall = ref 0.0 in
    Array.iter
      (fun s ->
         peak := Float.max !peak s.value;
         fall := Float.max !fall ((!peak -. s.value) /. !peak))
      steps;
    { total_return = steps.(n - 1).value -. 1.0
    ; mean_return
    ; volatility
    ; sharpe =
        (if volatility > 0.0
         then mean_return /. volatility *. Float.sqrt periods_per_year
         else 0.0)
    ; max_drawdown = !fall
    ; turnover =
        mean (fun s -> Array.fold_left (fun t z -> t +. Float.abs z) 0.0 s.trades /. 2.0)
    ; costs = Array.fold_left (fun t s -> t +. s.cost) 0.0 steps
    }
  ;;
end
