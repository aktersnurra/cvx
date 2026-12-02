(** Portfolio optimization terms, as {!Cvx} expressions and constraints.

    The library supplies terms; the caller combines them with [Cvx.minimize],
    [Cvx.maximize] and the operators of [Cvx.Syntax]. Every term has the
    curvature its mathematics gives it, so a problem that is not convex does not
    compile.

    Conventions:
    - A weight vector [w] has one entry per asset, the fraction of portfolio
      value held in it. A negative entry is a short position.
    - Cash is not special. Add it as an asset with no risk if it is wanted.
    - Returns are simple returns per period. *)

open Cvx

(** [Fᵀw], the exposure of the weights to each factor or sector, for loadings
    with one row per asset and one column per factor: for a penalty on exposure,
    or a limit on the risk it carries. {!Limit.exposure} and {!Limit.neutral}
    are the plain limits.

    @raise Invalid_argument if the dimensions disagree. *)
val exposures : loadings:float array array -> (yes, yes) t -> (_, _) t

module Return : sig
  (** [expected mu w] is [muᵀw]. *)
  val expected : float array -> (yes, yes) t -> (_, _) t

  (** [scenarios r w] is [r w]: the portfolio return in each scenario, for a
      matrix with one row per scenario and one column per asset. Its negation is
      the vector of losses that the scenario risk measures take. *)
  val scenarios : float array array -> (yes, yes) t -> (_, _) t

  (** [cumulative r w] is the running sum of [scenarios r w], for rows in time
      order: the path the drawdown measures take. Returns are added, not
      compounded. *)
  val cumulative : float array array -> (yes, yes) t -> (_, _) t

  (** [expected_param mu w] is [muᵀw] for a forecast [mu] that is a parameter,
      so that it can change between solves. *)
  val expected_param : (yes, yes) t -> (yes, yes) t -> (_, _) t

  (** [log_growth r w] is the mean of [log (1 + r w)] over the scenarios: the
      growth rate of wealth that is reinvested. Maximizing it is the Kelly
      criterion. Needs a solver with the exponential cone. *)
  val log_growth : float array array -> (yes, yes) t -> (no, _) t

  (** One regime of a forecast that is a mixture of normal distributions:
      with this probability, the returns have this mean and covariance. *)
  type component =
    { probability : float
    ; mean : float array
    ; covariance : Psd.t
    }

  (** The return for certain that is worth as much as the portfolio to an
      investor with exponential utility, when the returns come from a
      mixture of normal distributions:
      [−(1/γ) log E exp(−γ wᵀr)] for the risk aversion [γ]. Maximizing it
      maximizes the expected utility (Luxenberg and Boyd 2023, problem (7)).

      With one component it is [μᵀw − (γ/2) wᵀΣw]. With several it also
      counts what the variance leaves out: a regime that is unlikely and bad
      weighs more than its share of the variance. The components are the
      regimes of the next period, for example from a regime-switching model.
      Needs a solver with the exponential cone.

      @raise Invalid_argument
        if [risk_aversion] is not positive, there is no component, a
        probability is not positive, the probabilities do not sum to one, or
        a dimension disagrees. *)
  val certainty_equivalent
    :  risk_aversion:float
    -> component list
    -> (yes, yes) t
    -> (no, _) t

  (** The least expected return over forecasts in an ellipsoid around [mu]:
      [muᵀw - radius · sqrt (wᵀSw)] for the shape matrix [S]. Needs a solver
      with the second-order cone.

      @raise Invalid_argument if [radius] is negative or not finite. *)
  val worst_case_expected
    :  float array
    -> radius:float
    -> shape:Psd.t
    -> (yes, yes) t
    -> (no, yes) t
end

module Risk : sig
  (** [variance sigma w] is [wᵀΣw]. In an objective it keeps the problem a
      quadratic program. *)
  val variance : Psd.t -> (yes, yes) t -> (_, no) t

  (** [sqrt (wᵀΣw)]. Needs a solver with the second-order cone. *)
  val volatility : Psd.t -> (yes, yes) t -> (_, no) t

  (** The variance under a factor model, [wᵀ(F Ω Fᵀ + D)w]:
      - [loadings] is [F], one row per asset and one column per factor;
      - [factor_cov] is [Ω];
      - [specific] is the diagonal of [D], one variance per asset.

      The asset-by-asset matrix is never formed.

      @raise Invalid_argument
        if the dimensions disagree, or a specific variance is negative or not
        finite. *)
  val factor_variance
    :  loadings:float array array
    -> factor_cov:Psd.t
    -> specific:float array
    -> (yes, yes) t
    -> (_, no) t

  (** [(w - b)ᵀΣ(w - b)]: the variance of the return over the benchmark's. *)
  val tracking_error : Psd.t -> benchmark:float array -> (yes, yes) t -> (_, no) t

  (** [empirical_tracking_error r ~benchmark w] is the mean squared difference
      between the portfolio's return [r w] and the benchmark's, one benchmark
      return per row of [r].

      @raise Invalid_argument if the lengths disagree. *)
  val empirical_tracking_error
    :  float array array
    -> benchmark:float array
    -> (yes, yes) t
    -> (_, no) t

  (** As {!empirical_tracking_error}, but a miss larger than the threshold [M]
      counts as [M (2 |miss| - M)] instead of its square, so that a few large
      misses do not decide the answer.

      The expression contains variables of its own, as {!cvar} does: it has the
      stated value in a minimized objective or an upper bound that is active,
      and is an upper bound on it elsewhere.

      @raise Invalid_argument
        if the lengths disagree or the threshold is not positive. *)
  val huber_tracking_error
    :  float array array
    -> benchmark:float array
    -> threshold:float
    -> (yes, yes) t
    -> (_, no) t

  (** The largest root mean square of the scenario returns [R w] over scenario
      matrices [R] within [radius] of [r], the distance being the root of the
      sum of squared differences: [(‖r w‖₂ + radius ‖w‖₂) / sqrt T]. Needs a
      solver with the second-order cone.

      @raise Invalid_argument if [radius] is negative or not finite. *)
  val worst_case_volatility
    :  float array array
    -> radius:float
    -> (yes, yes) t
    -> (_, no) t

  (** The largest of the variances under several covariance matrices.

      @raise Invalid_argument on an empty list. *)
  val worst_case_variance : Psd.t list -> (yes, yes) t -> (_, no) t

  (** {2 Of scenario losses}

      Each takes a vector with the loss in every scenario, all scenarios equally
      likely: [neg (Return.scenarios r w)]. A measure that does not decrease
      when a loss grows also accepts convex losses. *)

  (** The mean distance of a loss from the mean loss. *)
  val mean_absolute_deviation : (yes, yes) t -> (_, no) t

  (** The mean squared excess of a loss over the mean loss: the variance counted
      on the bad side only. *)
  val semivariance : (yes, yes) t -> (_, no) t

  (** The mean of [shortfall^order], where the shortfall is how far the return
      falls below [target] (default 0), and zero when it does not. Order 1 is
      linear and order 2 keeps an objective quadratic; any other order needs a
      solver with the power cone.

      @raise Invalid_argument if [order < 1] or a number is not finite. *)
  val lower_partial_moment : order:float -> ?target:float -> (yes, _) t -> (_, no) t

  (** The largest loss. *)
  val worst_case : (yes, _) t -> (_, no) t

  (** The conditional value at risk: the mean of the worst [1 - level] share of
      the losses, so [~level:0.95] averages the worst 5%.

      The expression contains a variable of its own, the threshold. It has the
      stated value where the solver has a reason to make it small: in a
      minimized objective, or in an upper bound that is active. Elsewhere it is
      an upper bound on the measure; use {!Value.cvar} to report it. Each call
      makes a new variable, so bind the result once.

      @raise Invalid_argument if [level] is not strictly between 0 and 1. *)
  val cvar : level:float -> (yes, _) t -> (_, no) t

  (** {2 Measures with constraints of their own}

      Some measures are the least value of an expression over extra variables
      that must satisfy constraints. Such a measure comes as a [value] to use
      like any convex expression and a constraint that must be added to the
      problem. Without the constraint the value means nothing.

      As with {!cvar}, the value is the measure where the solver has a reason to
      make it small, and an upper bound on it elsewhere; each call makes new
      variables. *)

  (** A covariance matrix that is a parameter, so that a compiled problem can be
      solved again with another risk model. *)
  module Covariance : sig
    type t

    (** A covariance matrix of the given number of assets, to be given its value
        at each solve. [name] tells two of them apart in one problem.

        @raise Invalid_argument if the number is less than 1. *)
    val create : ?name:string -> int -> t

    (** [wᵀΣw], as {!Risk.variance}. *)
    val variance : t -> (yes, yes) Cvx.t -> (_, no) Cvx.t

    (** The matrix for one solve.

        @raise Invalid_argument if it is of another size. *)
    val bind : t -> Psd.t -> Param.binding list
  end

  type constrained =
    { value : (yes, no) t
    ; subject_to : Constraint.t
    }

  (** The largest variance [wᵀΣw] over the covariance matrices [Σ] that lie
      entry by entry between [lower] and [upper]. Only positive semidefinite
      matrices count, so the limits themselves need not be. Needs a solver with
      the semidefinite cone. The constraint is named ["worst-case variance"].

      For a covariance known to within a distance of an estimate, see
      {!worst_case_variance_ellipsoid}.

      @raise Invalid_argument
        if a limit is not symmetric or not of the size of [w], or [lower]
        exceeds [upper] somewhere. *)
  val worst_case_variance_box
    :  lower:float array array
    -> upper:float array array
    -> (yes, yes) t
    -> constrained

  (** The largest variance [wᵀΣw] over the covariance matrices [Σ] within
      [radius] of the estimate, the distance being
      [sqrt (vec(Σ - E)ᵀ S⁻¹ vec(Σ - E))] for the shape matrix [S] over the [n²]
      entries taken row by row. A diagonal [S] gives each entry its own scale.
      Only positive semidefinite matrices count. Needs a solver with the
      semidefinite cone. The constraint is named ["worst-case variance"].

      [S] should treat entry [(i, j)] as it treats [(j, i)]; if it does not, the
      value is an upper bound on the worst case.

      @raise Invalid_argument
        if the estimate is not of the size of [w], the shape is not of dimension
        [n²], or [radius] is negative or not finite. *)
  val worst_case_variance_ellipsoid
    :  Psd.t
    -> radius:float
    -> shape:Psd.t
    -> (yes, yes) t
    -> constrained

  (** The fall of a path from its running maximum, period by period, for a path
      with one entry per period, such as {!Return.cumulative}: a vector, for a
      limit on every period or as the losses of another measure. The constraint
      is named ["drawdown"].

      The path is taken to start at zero before its first entry, so a loss in
      the first period is a fall. This holds for every drawdown measure here and
      in {!Value}. It is Palomar's definition in 6.3.11; his linear programs in
      10.5 start at the first entry instead, and give a smaller number when the
      path is below zero before its first peak.

      Each entry is no less than the true fall, and equal to it when something
      pushes it down, which a limit from above or a measure that is minimized
      does. *)
  val drawdowns : (yes, yes) t -> constrained

  (** The largest fall of a path from its running maximum, for a path with one
      entry per period, such as {!Return.cumulative}. The constraint is named
      ["drawdown"]. *)
  val max_drawdown : (yes, yes) t -> constrained

  (** The mean fall of a path from its running maximum. *)
  val average_drawdown : (yes, yes) t -> constrained

  (** The conditional drawdown at risk: {!cvar} of the falls from the running
      maximum.

      @raise Invalid_argument if [level] is not strictly between 0 and 1. *)
  val cdar : level:float -> (yes, yes) t -> constrained

  (** The entropic value at risk of scenario losses: the tightest bound on the
      value at risk that the moment generating function gives. It lies between
      {!cvar} at the same level and the worst case. Needs a solver with the
      exponential cone. The constraint is named ["evar"].

      @raise Invalid_argument if [level] is not strictly between 0 and 1. *)
  val evar : level:float -> (yes, _) t -> constrained

  (** The same measures of given numbers, for reporting.

      Each raises [Invalid_argument] on an empty array, on an entry that is not
      finite, and on the arguments its counterpart above rejects. *)
  module Value : sig
    val mean_absolute_deviation : float array -> float
    val semivariance : float array -> float
    val lower_partial_moment : order:float -> ?target:float -> float array -> float
    val worst_case : float array -> float
    val cvar : level:float -> float array -> float
    val max_drawdown : float array -> float
    val average_drawdown : float array -> float
    val cdar : level:float -> float array -> float

    (** Found by a one-dimensional search, to about ten digits. *)
    val evar : level:float -> float array -> float
  end

  (** Drawdown control, as in Nystrup, Boyd, Lindström and Madsen (2019),
      equation (6): the risk aversion to use at a [drawdown], so that the
      portfolio takes less risk the closer its fall from its highest value
      is to [limit]. It is [risk_aversion · limit / (limit − drawdown)]:
      [risk_aversion] at a new high, twice that at half of the limit.

      At the limit the risk aversion would be without bound. The cushion
      [limit − drawdown] is therefore at least [least_cushion], by default a
      hundredth of [limit], which gives at most 100 times [risk_aversion].

      Use the result in an objective [μᵀw − γ wᵀΣw] with cash among the
      choices, so that a higher [γ] moves the portfolio into cash. This
      reacts to losses that happened. It does not see them coming, and a
      fall in one period can pass the limit. Decide often: the control
      weakens when the portfolio changes only now and then. Close to the
      limit the portfolio holds little, so it climbs back slowly.

      @raise Invalid_argument
        if [risk_aversion] is not positive, [limit] is not between 0 and 1,
        [drawdown] is not between 0 and 1, or [least_cushion] is not
        positive or is more than [limit]. *)
  val drawdown_aversion
    :  ?least_cushion:float
    -> limit:float
    -> drawdown:float
    -> float
    -> float
end

(** Costs of trading and of holding. A trade vector [z] is the change in
    weights, [w - w_prev]. Rates are per asset and must not be negative.

    Each raises [Invalid_argument] if the number of rates is not the number of
    assets, or a rate is negative or not finite. *)
module Cost : sig
  (** [Σ aᵢ|zᵢ|]: half the bid-ask spread, and commissions. *)
  val linear : rate:float array -> (yes, yes) t -> (_, no) t

  (** [Σ b σᵢ |zᵢ|^(3/2) / vᵢ^(1/2)]: the price moved by the trade itself.
      [sigma] is each asset's volatility over the period and [volume] its traded
      volume as a multiple of the portfolio value; [coefficient] is [b], 1 by
      default. Needs a solver with the power cone.

      @raise Invalid_argument also if a volume is not positive. *)
  val market_impact
    :  ?coefficient:float
    -> sigma:float array
    -> volume:float array
    -> (yes, yes) t
    -> (_, no) t

  (** [Σ cᵢzᵢ²]. Keeps an objective quadratic. *)
  val quadratic : rate:float array -> (yes, yes) t -> (_, no) t

  (** [Σ sᵢ max(-wᵢ, 0)]: the fee for holding short positions. *)
  val borrow : rate:float array -> (yes, yes) t -> (_, no) t

  (** [‖z‖₁ / 2]: the share of the portfolio that changes hands. This is Boyd's
      definition; a limit written on [‖z‖₁] itself is twice as large. Boyd
      leaves the cash trade out: if [z] has an entry for cash, buying 10% of an
      asset with cash counts as 10% here and 5% there. Pass the trades without
      it ({!Cvx.slice}) for his number. *)
  val turnover : (yes, yes) t -> (_, no) t
end

(** Constraints on a weight vector. Each carries a name, which is what an
    infeasible problem reports. *)
module Limit : sig
  (** The weights sum to one. Named ["budget"]. *)
  val budget : (yes, yes) t -> Constraint.t

  (** The weights sum to zero. Named ["dollar neutral"]. *)
  val dollar_neutral : (yes, yes) t -> Constraint.t

  (** No short positions. Named ["long only"]. *)
  val long_only : (yes, yes) t -> Constraint.t

  (** A lower and an upper limit per asset. Named ["lower bound"] and
      ["upper bound"]. *)
  val bounds : lower:float array -> upper:float array -> (yes, yes) t -> Constraint.t

  (** [leverage w l] is [‖w‖₁ ≤ l]: long plus short positions are at most [l]
      times the portfolio value. Every entry of [w] counts: where one of them is
      cash, pass the others with [Cvx.slice]. Named ["leverage"]. *)
  val leverage : (yes, yes) t -> float -> Constraint.t

  (** The [largest] biggest positions, long or short, add up to [at_most] at the
      most: the sum is over [|w|]. For the largest signed weights, which differs
      when there are short positions, use [Cvx.sum_largest w]. Named
      ["concentration"]. *)
  val concentration : (yes, yes) t -> largest:int -> at_most:float -> Constraint.t

  (** Limits on [Fᵀw], the exposure to each factor or sector, for loadings with
      one row per asset and one column per factor. Named ["lower exposure"] and
      ["upper exposure"]. *)
  val exposure
    :  loadings:float array array
    -> lower:float array
    -> upper:float array
    -> (yes, yes) t
    -> Constraint.t

  (** No exposure to any of the factors: [Fᵀw = 0]. Named ["neutral"]. *)
  val neutral : loadings:float array array -> (yes, yes) t -> Constraint.t

  (** No covariance with the benchmark portfolio: [bᵀΣw = 0]. Named
      ["beta neutral"]. *)
  val beta_neutral : Psd.t -> benchmark:float array -> (yes, yes) t -> Constraint.t

  (** [turnover z ~at_most] limits {!Cost.turnover} of the trades. Named
      ["turnover"]. *)
  val turnover : (yes, yes) t -> at_most:float -> Constraint.t

  (** [|zᵢ| ≤ at_most · volumeᵢ]: no trade is more than a share of the asset's
      traded volume, with [volume] as a multiple of the portfolio's value, as
      in {!Cost.market_impact}. Named ["participation"]. *)
  val participation : (yes, yes) t -> volume:float array -> at_most:float -> Constraint.t

  (** [relative_drawdown path ~at_most] limits the fall of the portfolio value
      from its running maximum, as a fraction of that maximum, in every period:
      [(peak - value) / peak ≤ at_most], for a path with one entry per period,
      such as {!Return.cumulative}. The value is [1 + path], and it starts at 1
      before the first entry of the path, so the peak is never below 1 and a
      loss in the first period is a fall. Named ["relative drawdown"].

      This is the largest of Palomar's normalised drawdowns (6.3.11), on returns
      that are added. It is a limit and not a measure in {!Risk} because the
      ratio is not convex in the weights, while a fixed limit on it is linear.
      For a fall in absolute terms, limit {!Risk.max_drawdown}.

      @raise Invalid_argument
        if [at_most] is not finite, is negative, or is 1 or more. *)
  val relative_drawdown : (yes, yes) t -> at_most:float -> Constraint.t

  (** An upper limit on any convex risk measure. Named ["risk"]. *)
  val risk : (yes, _) t -> at_most:float -> Constraint.t

  (** A lower limit on any concave return. Named ["return"]. *)
  val return : (_, yes) t -> at_least:float -> Constraint.t
end

(** Problems that are convex only after a change of variables. Each comes as the
    problem to solve and a function that reads the weights from its solution,
    since the variable solved for is not the weight vector. *)
module Formulation : sig
  type t =
    { problem : Problem.t
    ; weights : Solution.t -> float array
    }

  (** The limits that survive the change of variables in {!max_sharpe}. *)
  type limit =
    | Long_only
    | Lower of float array (** a lower limit per asset *)
    | Upper of float array (** an upper limit per asset *)
    | Leverage of float (** as {!Limit.leverage} *)
    | Return_at_least of float (** a floor on the expected return [muᵀw] *)
    | Exposure of
        { loadings : float array array
        ; lower : float array
        ; upper : float array
        }
    (** as {!Limit.exposure}; equal limits of zero make the portfolio
            neutral *)

  (** The fully invested portfolio with the largest ratio of expected return
      above [risk_free] (default 0) to volatility.

      The problem is infeasible when no portfolio within the limits earns more
      than the risk-free return.

      [weights] raises [Invalid_argument] if the solution cannot be scaled to
      weights that sum to one, which happens when the best ratio is only
      approached by ever more leveraged portfolios. The test is that the scale
      is below a millionth of the size of the solution, since a solver leaves it
      near zero and not at it.

      @raise Invalid_argument if the dimensions disagree. *)
  val max_sharpe : ?risk_free:float -> ?limits:limit list -> mu:float array -> Psd.t -> t

  (** The fully invested portfolio with the largest ratio of expected return
      above the benchmark portfolio's to the volatility of the difference from
      it. The limits are on the portfolio, not on the difference.

      Every step from the benchmark in the best direction has the same ratio,
      however long, so something has to bound the weights: one of [Long_only],
      [Lower], [Upper] or [Leverage] is required. Within the limits the weights
      are one of many with that ratio; which one is up to the solver.

      The problem is infeasible when no portfolio within the limits earns more
      than the benchmark.

      @raise Invalid_argument
        if the dimensions disagree or no limit bounds the weights. *)
  val max_information_ratio
    :  limits:limit list
    -> mu:float array
    -> benchmark:float array
    -> Psd.t
    -> t

  (** The long-only, fully invested portfolio in which the assets contribute to
      the variance in proportion to [budgets]: with budgets that sum to one,
      [wᵢ(Σw)ᵢ = bᵢ wᵀΣw]. Equal shares by default. Needs a solver with the
      exponential cone.

      @raise Invalid_argument
        if the dimensions disagree or a budget is not positive. *)
  val risk_parity : ?budgets:float array -> Psd.t -> t
end

(** Trading over several periods at once, after Boyd et al.: choose the weights
    of every period ahead so that the forecast returns less the penalties are as
    large as possible, execute the first trade, and solve again next period with
    new forecasts.

    The problem is compiled once. The current holdings and the forecast of each
    period are parameters. *)
module Multi_period : sig
  type t

  (** Maximizes, summed over the periods, the forecast return of the weights
      less [penalty], subject to the weights of every period summing to one
      (named ["budget"]) and to [limits].

      Both functions are called once per period, numbered from 0, with that
      period's weights and its trades: the change from the period before, or
      from the current holdings in period 0. [penalty] is where risk, trading
      costs and holding costs go, each already multiplied by its weight. A
      target for the end of the horizon is a limit on the last period.

      With [costs], the costs are paid out of the portfolio instead, which is
      Boyd's self-financing condition: the budget of each period becomes
      [1ᵀz + costs ≤ 0] for its trades [z], so what is bought and what the
      trading costs come out of what is sold, and the weights sum to less than
      one afterwards. Weights stay fractions of the value before the first
      trade. The sum of the last period's weights is then added to the
      objective, so that a cost paid counts against the return it buys; this
      is Boyd's problem (4.3), where the costs are in the objective and in the
      budget. A cost given here should not also be in [penalty]. The budget is
      an inequality, but nothing is given away, since what is left counts.

      @raise Invalid_argument if [assets] or [horizon] is less than 1. *)
  val create
    :  assets:int
    -> horizon:int
    -> ?penalty:
         (period:int
          -> weights:(yes, yes) Cvx.t
          -> trades:(yes, yes) Cvx.t
          -> (yes, no) Cvx.t)
    -> ?costs:
         (period:int
          -> weights:(yes, yes) Cvx.t
          -> trades:(yes, yes) Cvx.t
          -> (yes, no) Cvx.t)
    -> ?limits:
         (period:int
          -> weights:(yes, yes) Cvx.t
          -> trades:(yes, yes) Cvx.t
          -> Constraint.t list)
    -> unit
    -> t

  val problem : t -> Problem.t

  (** The parameter values for one solve: the current weights, and one row of
      forecast returns per period. The holdings should sum to one: without
      [costs] the first period's weights do, so the first trade makes up any
      difference.

      @raise Invalid_argument if a dimension disagrees. *)
  val bind
    :  t
    -> holdings:float array
    -> forecasts:float array array
    -> Param.binding list

  (** The weights of every period, first period first. *)
  val plan : t -> Solution.t -> float array array

  (** The trade to execute now: the first period's weights less the holdings. *)
  val first_trade : t -> Solution.t -> float array

  (** The solution with its plan moved one period on, the last period repeated:
      the warm start for the next period's solve. *)
  val shifted : t -> Solution.t -> Solution.t
end

(** Estimates of the inputs from a history of returns, one row per period,
    oldest first. These are the plain estimators; they are a starting point and
    not a view on how inputs should be estimated.

    A covariance from more periods than assets is factorized, which drops what
    is below about [1e-10] of its largest entry: an asset whose volatility is
    a hundred-thousandth of another's comes out with no risk at all.

    Each raises [Invalid_argument] on a history that is too short, has rows of
    different lengths, or has an entry that is not finite. *)
module Estimate : sig
  (** The mean return of each asset. *)
  val mean : float array array -> float array

  (** The sample covariance, about the mean, divided by one less than the number
      of periods. Needs two periods. *)
  val covariance : float array array -> Psd.t

  (** The mean with weights that halve every [halflife] periods back from the
      last.

      @raise Invalid_argument if [halflife] is not positive. *)
  val ewma_mean : halflife:float -> float array array -> float array

  (** The covariance about {!ewma_mean} with the same weights, which sum to one.
      Needs two periods.

      @raise Invalid_argument if [halflife] is not positive. *)
  val ewma_covariance : halflife:float -> float array array -> Psd.t

  (** The iterated EWMA of Engle (2002), as in section 2.5 of Johansson,
      Ogut, Pelger, Schmelzer and Boyd (2023): a prediction of the covariance
      of the next period that lets the volatilities change faster than the
      correlations.

      + The volatility of each asset is the root of the weighted mean of its
        squared returns, with weights that halve every [volatility_halflife]
        periods.
      + Each return is divided by the volatility predicted for its period
        from the periods before it, and cut at [± clip] (default 4.2).
      + The correlation is that of these standardized returns, with weights
        that halve every [correlation_halflife] periods.

      The returns are not centered: at a horizon of days the mean is small
      next to the volatility. A common choice is a correlation half-life of
      two to three times the volatility half-life. With fewer periods than
      assets the estimate is singular. Use {!shrink} or {!factor_model} on
      it. Needs two periods.

      @raise Invalid_argument
        if a half-life or [clip] is not positive, or an asset has no return
        other than zero after the first period. *)
  val iewma
    :  ?clip:float
    -> volatility_halflife:float
    -> correlation_halflife:float
    -> float array array
    -> Psd.t

  (** [(1 - intensity) Σ + intensity v I] for the mean variance [v]: towards
      equal variances and no correlation, which steadies a covariance estimated
      from few periods.

      @raise Invalid_argument if [intensity] is not between 0 and 1. *)
  val shrink : intensity:float -> Psd.t -> Psd.t

  (** The intensity for {!shrink} that Ledoit and Wolf (2004, "A
      well-conditioned estimator for large-dimensional covariance matrices")
      estimate from the returns: large when there are few periods for the
      number of assets, small when the variances differ much or the assets are
      strongly correlated. Between 0 and 1. It is 0 for one asset, for returns
      that never change, and when the covariance is already the target. Needs
      two periods; from only two it is 0, or a rounding error above it.

      Equal to scikit-learn's [ledoit_wolf_shrinkage], except that a rounding
      error below 0 is returned as 0. Since {!covariance} divides by one less
      than the number of periods [T] and scikit-learn by [T],
      [shrink ~intensity:(ledoit_wolf_intensity r) (covariance r)] is
      [T / (T - 1)] times scikit-learn's [LedoitWolf().fit(r).covariance_]. *)
  val ledoit_wolf_intensity : float array array -> float

  (** The arguments of {!Risk.factor_variance}. *)
  type factor_model =
    { loadings : float array array (** one row per asset, one column per factor *)
    ; factor_cov : Psd.t
    ; specific : float array (** one variance per asset *)
    }

  (** The statistical factor model of a covariance matrix: its [factors] leading
      principal components, their variances, and for each asset what is left of
      its variance. Every variance is kept; covariances are kept as far as the
      factors explain them.

      @raise Invalid_argument
        if [factors] is less than 1 or more than the number of assets. *)
  val factor_model : factors:int -> Psd.t -> factor_model

  (** The factor model of returns explained by factors you observe, such as
      the return of the market (Palomar 3.6.2, the macroeconomic model).
      [factors] has one row per period and one column per factor. The loadings
      are the least-squares fit of each asset's returns to the factors and a
      constant. [factor_cov] is the sample covariance of the factors, and
      [specific] the sample variance of what the fit leaves.

      @raise Invalid_argument
        if the periods of [factors] and of the returns differ, there are fewer
        than two periods more than factors, an entry is not finite, or a factor
        is a combination of the others. *)
  val macroeconomic_factor_model
    :  factors:float array array
    -> float array array
    -> factor_model

  (** The factor model of returns with loadings you supply, such as each
      asset's industry or style (Palomar 3.6.2, the fundamental model in
      Barra's form). [loadings] has one row per asset and one column per
      factor. Each period's factors are the least-squares fit of that
      period's returns to the loadings, with no constant: give a column of
      ones for one. [factor_cov] is the sample covariance of those factors,
      and [specific] the sample variance of what the fit leaves.

      @raise Invalid_argument
        if [loadings] does not have a row per asset, an entry is not finite, or
        a loading is a combination of the others. *)
  val fundamental_factor_model
    :  loadings:float array array
    -> float array array
    -> factor_model

  (** The point with the least total distance to the periods' returns
      (Palomar 3.3.3): a mean that an outlier moves little. With one asset it
      is the median. *)
  val spatial_median : float array array -> float array

  (** The mean and the covariance of returns with heavy tails: the maximum
      likelihood estimate under a Student t distribution with [nu] degrees of
      freedom, 4 unless given (Palomar 3.5.2, algorithm 3.1). Each period
      counts for less the further it is from the mean, so an outlier moves the
      estimate little. A large [nu] gives the sample estimates.

      The covariance is [nu / (nu − 2)] times the scatter matrix of the
      distribution.

      [shrinkage], from 0 to 1 and 0 unless given, draws the covariance
      towards the mean of the sample variances on the diagonal, as {!shrink}
      does for a sample covariance. The scatter is then
      [(1 − shrinkage) S + shrinkage · level · I] at each step, for [S] the
      weighted scatter of the periods. This is the estimate of largest
      likelihood under a penalty on a scatter far from [level · I]. It exists
      for any number of periods from two on: use it when there are few
      periods for the assets. There is no rule here for the best value.

      @raise Invalid_argument
        if [nu] is not more than 2, [shrinkage] is not from 0 to 1, or,
        without shrinkage, there are fewer than two periods more than assets
        or some returns are combinations of the others.
      @raise Failure if the iteration does not settle. *)
  val student_t
    :  ?nu:float
    -> ?shrinkage:float
    -> float array array
    -> float array * Psd.t

  (** Tyler's estimate of the shape of the covariance (Palomar 3.5.3): only
      the direction of each period's returns from [center] counts, not the
      distance, so it holds for any tails. [center] is the {!spatial_median}
      unless given. A period at the center is left out.

      The estimate has no scale of its own. Its trace is the number of
      assets, unless you give [variances], one per asset, from an estimate you
      trust: then it is scaled by the mean of [variance / diagonal], Palomar's
      rule.

      [shrinkage], from 0 to 1 and 0 unless given, draws the shape towards the
      identity: the estimator of Chen, Wiesel and Hero (2011), which exists
      for any number of periods. {!tyler_shrinkage} gives their value for it.
      The scale is put on after the shrinkage.

      @raise Invalid_argument
        if a length disagrees, a variance is not positive, [shrinkage] is not
        from 0 to 1, or, without shrinkage, there are not more periods away
        from the center than assets or some returns are combinations of the
        others.
      @raise Failure if the iteration does not settle. *)
  val tyler
    :  ?center:float array
    -> ?variances:float array
    -> ?shrinkage:float
    -> float array array
    -> Psd.t

  (** The shrinkage for {!tyler} that Chen, Wiesel and Hero (2011) derive
      for the least expected error, their (13): near 0 with many periods for
      the assets, near 1 with few. Give the same [center] to both.

      @raise Invalid_argument
        if the center has another length or every period is at the center. *)
  val tyler_shrinkage : ?center:float array -> float array array -> float

  (** [risk_aversion · Σ · market]: the expected returns under which the market
      portfolio is the best one for an investor who maximizes
      [μᵀw − (risk_aversion / 2) wᵀΣw]. They are returns over the rate cash
      earns. The prior of {!black_litterman}.

      @raise Invalid_argument
        if [market] is not one finite weight per asset, or [risk_aversion] is
        not finite. *)
  val implied_returns : risk_aversion:float -> market:float array -> Psd.t -> float array

  type posterior =
    { mean : float array
    ; covariance : Psd.t
    }

  (** Black and Litterman's expected returns: a prior moved towards views.

      [views] has one row per view and one column per asset, and [targets] one
      number per view: the view is that the returns weighted by the row come
      to the target. A row with a single 1 says what an asset returns; a row
      with a 1 and a -1 says by how much one asset beats another.

      The prior mean is uncertain with covariance [tau · Σ], [tau] being 0.05
      unless given. The views are uncertain with covariance [uncertainty],
      one row and column per view; unless given, each view is as uncertain as
      the prior is about the same thing, and independent of the others (He and
      Litterman's choice: the diagonal of [P · tau Σ · Pᵀ]). With that choice
      the mean does not depend on [tau]. A view with no uncertainty is met
      exactly.

      The mean is
      [prior + tau Σ Pᵀ (P tau Σ Pᵀ + Ω)⁻¹ (targets − P · prior)]. The
      covariance is that of the returns given the views: [Σ] plus what is
      left of the uncertainty about the mean,
      [tau Σ − tau Σ Pᵀ (P tau Σ Pᵀ + Ω)⁻¹ P tau Σ]. With no views these are
      the prior and [(1 + tau) Σ].

      @raise Invalid_argument
        if [tau] is not positive, a length disagrees, an entry is not finite,
        or a view held with certainty repeats what the views before it say or
        is about nothing. *)
  val black_litterman
    :  ?tau:float
    -> ?uncertainty:Psd.t
    -> prior:float array
    -> views:float array array
    -> targets:float array
    -> Psd.t
    -> posterior
end

(** One covariance prediction from several, with weights that follow which
    predictor did well lately. This is the dynamically weighted combination
    of Johansson, Ogut, Pelger, Schmelzer and Boyd (2023), chapter 3. With
    iterated EWMAs of several pairs of half-lives as the predictors
    ({!Estimate.iewma}) it is their CM-IEWMA.

    A predictor with short half-lives does well when the market changes, and
    one with long half-lives when it is calm. The weights are fitted on a
    few of the latest periods, about 10, and move between them. A predictor
    with no correlations among the others gives shrinkage, with an amount
    that the fit selects.

    {[
      (* Each day: the predictions for the day that just ended, kept from
         the day before, and its returns. Keep the latest ten. *)
      let c = Combination.weights latest in
      match solve (compile ~solver c.problem) with
      | Ok sol -> Combination.covariance (c.weights sol) todays_whiteners
      | Error _ -> (* keep the weights of the day before *)
    ]}

    The fit needs a solver with the exponential cone. Its size is the number
    of predictors, whatever the number of assets. *)
module Combination : sig
  (** A covariance prediction in the form that is combined: the lower
      triangle [L] with [L Lᵀ = Σ⁻¹]. Compute it once for each prediction and
      keep it for the periods in which the prediction is used. *)
  type whitener

  (** @raise Invalid_argument
        if the covariance is not positive definite. Use {!Estimate.shrink}
        first on an estimate from fewer periods than assets. *)
  val whitener : Psd.t -> whitener

  (** The log-likelihood of the returns of a period, under a normal
      distribution with mean zero and the predicted covariance:
      [−(n/2) log 2π − ½ log det Σ − ½ rᵀΣ⁻¹r]. Its mean over periods that
      the predictor did not see compares predictors: higher is better.

      @raise Invalid_argument
        if the number of returns is not that of the assets, or a return is
        not finite. *)
  val log_likelihood : whitener -> float array -> float

  type t =
    { problem : Problem.t
    ; weights : Solution.t -> float array
      (** one weight per predictor: not negative, with sum one *)
    }

  (** [weights periods] is the problem of the weights with the largest mean
      {!log_likelihood} over [periods], their problem (3.3). Each period has
      the prediction of every predictor for it, in the same order, and its
      returns. Each prediction must come from the periods before its own.
      The objective of the solution is that mean log-likelihood.

      The combination is of the whiteners, [L = Σ πₖ Lₖ], which makes the
      problem convex.

      @raise Invalid_argument
        if there is no period or no predictor, the periods differ in the
        number of predictors or assets, or a return is not finite. *)
  val weights : (whitener array * float array) array -> t

  (** [covariance pi whiteners] is the combined prediction [(L Lᵀ)⁻¹] for
      [L = Σ πₖ Lₖ].

      @raise Invalid_argument
        if the numbers of weights and predictors differ, a weight is
        negative, the weights do not sum to one, or the predictors differ in
        the number of assets. *)
  val covariance : float array -> whitener array -> Psd.t
end

(** From weights to an order that a broker takes. *)
module Shares : sig
  (** [of_weights ~value ~prices w] is the number of whole shares of each
      asset for the weights [w] of an account worth [value]: [w · value /
      price], cut towards zero. A count within rounding of a whole number is
      that number, so the weights of a holding give the holding back.

      No position is larger than its target, and none changes sign. Limits
      on the size of each weight, on the leverage and on the sum of long
      weights therefore still hold for the shares. What the cut leaves is
      cash: at most the price of one share for each asset. Limits that need
      weights to balance, such as market or factor neutrality, hold only to
      within that cash.

      [value] and [prices] are in one currency.

      @raise Invalid_argument
        if [value] or a price is not positive, a weight is not finite, or
        the lengths differ. *)
  val of_weights : value:float -> prices:float array -> float array -> int array
end

(** Running a policy over a history of returns: what it would have held, traded,
    paid and earned. Nothing here solves a problem; the policy is any function,
    usually one that solves a compiled problem with inputs estimated from the
    history it is given.

    Weights are fractions of the portfolio's value at the time. What is not held
    is cash that earns nothing, and costs are paid from it. *)
module Backtest : sig
  type step =
    { weights : float array (** held over the period, after trading *)
    ; trades : float array (** the change from what was held before *)
    ; cost : float (** paid for the trades, as a fraction of the value *)
    ; return : float (** of the portfolio over the period, after the cost *)
    ; value : float (** at the end of the period, starting from 1 *)
    }

  (** [run ~initial ~policy returns] goes through [returns], one row per period,
      oldest first. Before each period the policy is given the rows before it
      and the weights held, and answers with the weights to hold; it never sees
      the period it decides for. The rows it is given are the rows of [returns]
      themselves, not copies, and must be left as they are. [cost] is given the trades and answers with
      their cost as a fraction of the value; none by default. After the period
      the weights are what the returns made of them: a cost lowers the value
      and leaves the weights as they are.

      The policy is also given the [drawdown]: how far the value is below
      its highest so far, as a fraction of that. It is 0 at a new high.
      {!Risk.drawdown_aversion} turns it into a risk aversion.

      One step per period, fewer if the value falls to zero, where the run ends;
      the return of that last step is -1 at the least, however much more the
      positions lost.

      @raise Invalid_argument
        if there are no periods, an initial weight is not finite, a row is not
        of the length of [initial], a
        return is below -1 or not finite, the policy answers with another number
        of weights or one that is not finite, or a cost is negative or not
        finite. *)
  val run
    :  ?cost:(float array -> float)
    -> initial:float array
    -> policy:
         (history:float array array
          -> holdings:float array
          -> drawdown:float
          -> float array)
    -> float array array
    -> step array

  type account_step =
    { step : step
      (** in weights. The value starts from 1: times the first cash it is the
          worth of the account. The cost is the fees as a fraction of the
          worth before trading. *)
    ; shares : int array (** held over the period, after trading *)
    ; orders : int array (** shares bought, negative for sold *)
    ; fees : float (** paid for the orders, in currency *)
    ; cash : float (** after trading, in currency *)
    }

  (** [run_shares ~cash ~policy prices] is {!run} for an account that starts
      with [cash] and holds whole shares. [prices] has one row per date,
      oldest first, in the currency of the cash. At each date but the last
      the policy is given the returns between the rows so far and the weights
      held, and answers with weights. The account trades at the prices of
      that date to the shares of {!Shares.of_weights} for its worth, and
      holds them to the next date. There is one step for each date but the
      last, fewer if the worth falls to zero.

      [fee ~asset ~value] is the fee in currency for one order of [asset]
      with a traded value of [value], a positive number. It is asked for
      each asset whose number of shares changes. None by default. Use it for
      a commission with a least amount and for a fee on currency exchange:
      [fun ~asset:_ ~value -> Float.max 39. (0.0015 *. value)].

      Cash earns nothing. Nothing stops the cash from falling below zero:
      the weights are sized on the worth before the fees, so a policy that
      invests everything can lack the fees. Leave a share in cash, and read
      [cash] in the steps.

      Use prices adjusted for splits and dividends, so that their returns
      are total returns. The counts of shares in the past are then those of
      today's shares.

      @raise Invalid_argument
        if there are fewer than two rows, [cash] or a price is not positive,
        the rows differ in length, the policy answers with another number of
        weights or one that is not finite, a fee is negative or not finite,
        or the fees of a date are the whole worth of the account. *)
  val run_shares
    :  ?fee:(asset:int -> value:float -> float)
    -> cash:float
    -> policy:
         (history:float array array
          -> holdings:float array
          -> drawdown:float
          -> float array)
    -> float array array
    -> account_step array

  type summary =
    { total_return : float
    ; mean_return : float (** per period *)
    ; volatility : float (** standard deviation of the period returns *)
    ; sharpe : float
      (** [mean_return / volatility * sqrt periods_per_year], 0 when the
            volatility is 0 *)
    ; max_drawdown : float (** the largest fall from a peak, as a fraction of it *)
    ; turnover : float (** mean of [‖trades‖₁ / 2] *)
    ; costs : float (** the sum of the costs *)
    }

  (** [periods_per_year] is 1 by default, so the ratio is per period.

      @raise Invalid_argument on no steps. *)
  val summary : ?periods_per_year:float -> step array -> summary
end
