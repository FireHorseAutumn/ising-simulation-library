module Blocking = struct
  type summary = {
    samples : int;
    mean : float;
    standard_error : float;
    integrated_autocorrelation : float;
    block_size : int;
    blocks : int;
    reliable : bool;
  }

  let summarize ?(minimum_blocks = 16) values =
    if minimum_blocks < 2 then invalid_arg "Analysis.Blocking: minimum_blocks must be at least 2";
    let n = Array.length values in
    let base = Ising.Stats.summarize values in
    let target_block_size =
      if Ising.Model.finite base.integrated_autocorrelation then
        min n (max 1 (int_of_float (ceil (4.0 *. base.integrated_autocorrelation))))
      else n
    in
    let blocks = n / target_block_size in
    let block_means =
      Array.init blocks (fun block ->
          let total = ref 0.0 in
          for index = block * target_block_size to ((block + 1) * target_block_size) - 1 do
            total := !total +. values.(index)
          done;
          !total /. float_of_int target_block_size)
    in
    let standard_error =
      if blocks < 2 then nan
      else
        let block_mean = Array.fold_left ( +. ) 0.0 block_means /. float_of_int blocks in
        let variance =
          Array.fold_left
            (fun total value -> total +. ((value -. block_mean) ** 2.0))
            0.0 block_means
          /. float_of_int (blocks - 1)
        in
        sqrt (variance /. float_of_int blocks)
    in
    {
      samples = n;
      mean = base.mean;
      standard_error;
      integrated_autocorrelation = base.integrated_autocorrelation;
      block_size = target_block_size;
      blocks;
      reliable = blocks >= minimum_blocks;
    }
end

module Diagnostics = struct
  type replica_summary = {
    rhat : float;
    effective_samples : float;
    maximum_autocorrelation : float;
  }

  let mean values = Array.fold_left ( +. ) 0.0 values /. float_of_int (Array.length values)

  let sample_variance values =
    let n = Array.length values in
    if n < 2 then nan
    else
      let average = mean values in
      Array.fold_left (fun total value -> total +. ((value -. average) ** 2.0)) 0.0 values
      /. float_of_int (n - 1)

  let sub values start length = Array.init length (fun index -> values.(start + index))

  let drift_z values =
    let n = Array.length values in
    if n < 4 then nan
    else
      let first_length = n / 2 in
      let first = Ising.Stats.summarize (sub values 0 first_length) in
      let second = Ising.Stats.summarize (sub values first_length (n - first_length)) in
      let difference = abs_float (first.mean -. second.mean) in
      let error =
        sqrt
          ((first.standard_error ** 2.0) +. (second.standard_error ** 2.0))
      in
      if error = 0.0 then if difference = 0.0 then 0.0 else infinity
      else difference /. error

  let replicas series =
    let replica_count = Array.length series in
    if replica_count < 2 then invalid_arg "Analysis.Diagnostics.replicas: at least two replicas required";
    let n = Array.length series.(0) in
    if n < 2 then invalid_arg "Analysis.Diagnostics.replicas: at least two samples required";
    Array.iter
      (fun values ->
        if Array.length values <> n then
          invalid_arg "Analysis.Diagnostics.replicas: equal sample counts required")
      series;
    let summaries = Array.map Ising.Stats.summarize series in
    let within_variance =
      Array.fold_left
        (fun total values -> total +. sample_variance values)
        0.0 series
      /. float_of_int replica_count
    in
    let replica_means = Array.map mean series in
    let between_variance = float_of_int n *. sample_variance replica_means in
    let rhat =
      if within_variance = 0.0 then
        if between_variance = 0.0 then 1.0 else infinity
      else
        sqrt
          (((((float_of_int n -. 1.0) /. float_of_int n) *. within_variance)
           +. (between_variance /. float_of_int n))
          /. within_variance)
    in
    let maximum_autocorrelation =
      Array.fold_left
        (fun maximum summary ->
          let tau = summary.Ising.Stats.integrated_autocorrelation in
          if Ising.Model.finite tau then max maximum tau else infinity)
        1.0 summaries
    in
    let effective_samples =
      if Ising.Model.finite maximum_autocorrelation && maximum_autocorrelation > 0.0 then
        float_of_int (replica_count * n) /. maximum_autocorrelation
      else 0.0
    in
    { rhat; effective_samples; maximum_autocorrelation }
end

module Moments = struct
  type t = {
    samples : int;
    energy : float;
    energy_squared : float;
    absolute_magnetization : float;
    magnetization_squared : float;
    magnetization_fourth : float;
  }

  let mean values = Array.fold_left ( +. ) 0.0 values /. float_of_int (Array.length values)

  let of_series ~energy ~absolute_magnetization ~magnetization_squared =
    let n = Array.length energy in
    if n = 0 || Array.length absolute_magnetization <> n
       || Array.length magnetization_squared <> n
    then invalid_arg "Analysis.Moments.of_series: inconsistent empty series";
    let magnetization_fourth = Array.map (fun value -> value *. value) magnetization_squared in
    {
      samples = n;
      energy = mean energy;
      energy_squared = mean (Array.map (fun value -> value *. value) energy);
      absolute_magnetization = mean absolute_magnetization;
      magnetization_squared = mean magnetization_squared;
      magnetization_fourth = mean magnetization_fourth;
    }

  let of_weighted_series ~weights ~energy ~absolute_magnetization ~magnetization_squared =
    let n = Array.length energy in
    if n = 0 || Array.length weights <> n || Array.length absolute_magnetization <> n
       || Array.length magnetization_squared <> n
    then invalid_arg "Analysis.Moments.of_weighted_series: inconsistent empty series";
    Array.iter
      (fun weight ->
        if not (Ising.Model.finite weight) || weight < 0.0 then
          invalid_arg "Analysis.Moments.of_weighted_series: weights must be finite and nonnegative")
      weights;
    let maximum_weight = Array.fold_left max 0.0 weights in
    if maximum_weight = 0.0 then
      invalid_arg "Analysis.Moments.of_weighted_series: at least one positive weight required";
    let scaled_weights = Array.map (fun weight -> weight /. maximum_weight) weights in
    let total_weight = Array.fold_left ( +. ) 0.0 scaled_weights in
    let mean values =
      Array.fold_left
        (fun total (weight, value) -> total +. (weight *. value))
        0.0
        (Array.combine scaled_weights values)
      /. total_weight
    in
    {
      samples = n;
      energy = mean energy;
      energy_squared = mean (Array.map (fun value -> value *. value) energy);
      absolute_magnetization = mean absolute_magnetization;
      magnetization_squared = mean magnetization_squared;
      magnetization_fourth =
        mean (Array.map (fun value -> value *. value) magnetization_squared);
    }

  let pool replicas =
    let total_samples = Array.fold_left (fun total replica -> total + replica.samples) 0 replicas in
    if total_samples <= 0 then invalid_arg "Analysis.Moments.pool: no samples";
    let weighted selector =
      Array.fold_left (fun total replica -> total +. (float_of_int replica.samples *. selector replica)) 0.0 replicas
      /. float_of_int total_samples
    in
    {
      samples = total_samples;
      energy = weighted (fun replica -> replica.energy);
      energy_squared = weighted (fun replica -> replica.energy_squared);
      absolute_magnetization = weighted (fun replica -> replica.absolute_magnetization);
      magnetization_squared = weighted (fun replica -> replica.magnetization_squared);
      magnetization_fourth = weighted (fun replica -> replica.magnetization_fourth);
    }

  let pool_without replicas omitted =
    let kept = Array.init (Array.length replicas - 1) (fun index -> if index < omitted then replicas.(index) else replicas.(index + 1)) in
    pool kept
end

module Thermodynamics = struct
  type value = {
    mean : float;
    standard_error : float;
    leave_one_out : float array;
  }

  type summary = {
    energy : value;
    absolute_magnetization : value;
    susceptibility : value;
    heat_capacity : value;
    binder_cumulant : value;
  }

  type estimates = {
    energy : float;
    absolute_magnetization : float;
    susceptibility : float;
    heat_capacity : float;
    binder_cumulant : float;
  }

  let estimate ~size ~temperature moments =
    if size <= 0 || not (Ising.Model.finite temperature) || temperature <= 0.0 then
      invalid_arg "Analysis.Thermodynamics.estimate: invalid size or temperature";
    let open Moments in
    let energy_variance = max 0.0 (moments.energy_squared -. (moments.energy ** 2.0)) in
    {
      energy = moments.energy;
      absolute_magnetization = moments.absolute_magnetization;
      susceptibility = float_of_int size *. moments.magnetization_squared /. temperature;
      heat_capacity = float_of_int size *. energy_variance /. (temperature ** 2.0);
      binder_cumulant =
        1.0
        -. (moments.magnetization_fourth
           /. (3.0 *. moments.magnetization_squared ** 2.0));
    }

  let jackknife estimator replicas =
    let replica_count = Array.length replicas in
    if replica_count < 2 then invalid_arg "Analysis.Thermodynamics.jackknife: at least two replicas required";
    let leave_one_out = Array.init replica_count (fun omitted -> estimator (Moments.pool_without replicas omitted)) in
    let average = Array.fold_left ( +. ) 0.0 leave_one_out /. float_of_int replica_count in
    let standard_error =
      Array.fold_left (fun total value -> total +. ((value -. average) ** 2.0)) 0.0 leave_one_out
      *. (float_of_int (replica_count - 1) /. float_of_int replica_count)
      |> sqrt
    in
    (estimator (Moments.pool replicas), standard_error, leave_one_out)

  let summarize ~size ~temperature replicas : summary =
    let value selector =
      let mean, standard_error, leave_one_out =
        jackknife (fun moments -> selector (estimate ~size ~temperature moments)) replicas
      in
      { mean; standard_error; leave_one_out }
    in
    {
      energy = value (fun (estimates : estimates) -> estimates.energy);
      absolute_magnetization =
        value (fun (estimates : estimates) -> estimates.absolute_magnetization);
      susceptibility = value (fun (estimates : estimates) -> estimates.susceptibility);
      heat_capacity = value (fun (estimates : estimates) -> estimates.heat_capacity);
      binder_cumulant = value (fun (estimates : estimates) -> estimates.binder_cumulant);
    }
end

module Histogram = struct
  type weighting = {
    normalized : float array;
    effective_samples : float;
  }

  type replica = {
    energy : float array;
    absolute_magnetization : float array;
    magnetization_squared : float array;
  }

  type summary = {
    source_temperature : float;
    target_temperature : float;
    samples : int;
    effective_samples : float;
    effective_sample_fraction : float;
    thermodynamics : Thermodynamics.summary;
  }

  let weights ?base_weights ~source_temperature ~target_temperature ~energy () =
    if not (Ising.Model.finite source_temperature) || source_temperature <= 0.0
       || not (Ising.Model.finite target_temperature) || target_temperature <= 0.0
    then invalid_arg "Analysis.Histogram.weights: temperatures must be positive and finite";
    let n = Array.length energy in
    if n = 0 then invalid_arg "Analysis.Histogram.weights: empty energy series";
    let base_weights =
      match base_weights with
      | None -> Array.make n 1.0
      | Some values ->
          if Array.length values <> n then
            invalid_arg "Analysis.Histogram.weights: inconsistent base weights";
          values
    in
    let beta_change = (1.0 /. source_temperature) -. (1.0 /. target_temperature) in
    if not (Ising.Model.finite beta_change) then
      invalid_arg "Analysis.Histogram.weights: non-finite inverse-temperature change";
    let log_weights =
      Array.init n (fun index ->
          let base_weight = base_weights.(index) in
          if not (Ising.Model.finite base_weight) || base_weight < 0.0 then
            invalid_arg "Analysis.Histogram.weights: base weights must be finite and nonnegative";
          if not (Ising.Model.finite energy.(index)) then
            invalid_arg "Analysis.Histogram.weights: energies must be finite";
          if base_weight = 0.0 then neg_infinity
          else
            let value = log base_weight +. (beta_change *. energy.(index)) in
            if Ising.Model.finite value then value
            else invalid_arg "Analysis.Histogram.weights: non-finite logarithmic weight")
    in
    let maximum = Array.fold_left max neg_infinity log_weights in
    if not (Ising.Model.finite maximum) then
      invalid_arg "Analysis.Histogram.weights: at least one positive base weight required";
    let scaled = Array.map (fun value -> exp (value -. maximum)) log_weights in
    let total = Array.fold_left ( +. ) 0.0 scaled in
    let normalized = Array.map (fun value -> value /. total) scaled in
    let squared_total =
      Array.fold_left (fun sum value -> sum +. (value *. value)) 0.0 normalized
    in
    { normalized; effective_samples = 1.0 /. squared_total }

  let summarize ~size ~source_temperature ~target_temperature replicas =
    if size <= 0 then invalid_arg "Analysis.Histogram.summarize: size must be positive";
    if Array.length replicas < 2 then
      invalid_arg "Analysis.Histogram.summarize: at least two replicas required";
    let weightings =
      Array.map
        (fun replica ->
          let total_energy =
            Array.map (fun value -> float_of_int size *. value) replica.energy
          in
          weights ~source_temperature ~target_temperature ~energy:total_energy ())
        replicas
    in
    let moments =
      Array.map2
        (fun replica weighting ->
          Moments.of_weighted_series ~weights:weighting.normalized
            ~energy:replica.energy
            ~absolute_magnetization:replica.absolute_magnetization
            ~magnetization_squared:replica.magnetization_squared)
        replicas weightings
    in
    let samples =
      Array.fold_left (fun total replica -> total + Array.length replica.energy) 0 replicas
    in
    let squared_weight_total =
      Array.fold_left
        (fun total (replica, (weighting : weighting)) ->
          let sample_fraction =
            float_of_int (Array.length replica.energy) /. float_of_int samples
          in
          total
          +. (sample_fraction *. sample_fraction /. weighting.effective_samples))
        0.0
        (Array.combine replicas weightings)
    in
    let effective_samples = 1.0 /. squared_weight_total in
    {
      source_temperature;
      target_temperature;
      samples;
      effective_samples;
      effective_sample_fraction = effective_samples /. float_of_int samples;
      thermodynamics =
        Thermodynamics.summarize ~size ~temperature:target_temperature moments;
    }
end

let interpolate_crossing left_temperature right_temperature left_difference right_difference =
  if left_difference = 0.0 then Some left_temperature
  else if right_difference = 0.0 then Some right_temperature
  else if (left_difference < 0.0 && right_difference < 0.0)
          || (left_difference > 0.0 && right_difference > 0.0)
          || left_difference = right_difference
  then None
  else
    Some
      (left_temperature
      +. ((right_temperature -. left_temperature) *. left_difference
         /. (left_difference -. right_difference)))

let crossing_standard_error
    ~left_temperature
    ~right_temperature
    ~small_left
    ~small_left_error
    ~small_right
    ~small_right_error
    ~large_left
    ~large_left_error
    ~large_right
    ~large_right_error =
  let left_difference = small_left -. large_left in
  let right_difference = small_right -. large_right in
  let denominator = left_difference -. right_difference in
  if denominator = 0.0 then nan
  else
    let factor =
      (right_temperature -. left_temperature) /. (denominator ** 2.0)
    in
    let left_coefficient = factor *. right_difference in
    let right_coefficient = factor *. left_difference in
    sqrt
      (((left_coefficient *. small_left_error) ** 2.0)
      +. ((left_coefficient *. large_left_error) ** 2.0)
      +. ((right_coefficient *. small_right_error) ** 2.0)
      +. ((right_coefficient *. large_right_error) ** 2.0))

module Scaling = struct
  type fit = {
    intercept : float;
    slope : float;
    slope_standard_error : float;
    points : int;
    chi_square : float;
    degrees_of_freedom : int;
  }

  let fit ~x ~y ~standard_errors =
    let n = Array.length x in
    if n < 2 || Array.length y <> n || Array.length standard_errors <> n then
      invalid_arg "Analysis.Scaling.fit: inconsistent input";
    let errors_usable =
      Array.for_all (fun error -> Ising.Model.finite error && error > 0.0) standard_errors
    in
    let weights = Array.map (fun error -> if errors_usable then 1.0 /. (error ** 2.0) else 1.0) standard_errors in
    let total = Array.fold_left ( +. ) 0.0 weights in
    let sum_x = ref 0.0 in
    let sum_xx = ref 0.0 in
    let sum_y = ref 0.0 in
    let sum_xy = ref 0.0 in
    for index = 0 to n - 1 do
      let weight = weights.(index) in
      sum_x := !sum_x +. (weight *. x.(index));
      sum_xx := !sum_xx +. (weight *. x.(index) ** 2.0);
      sum_y := !sum_y +. (weight *. y.(index));
      sum_xy := !sum_xy +. (weight *. x.(index) *. y.(index))
    done;
    let delta = (total *. !sum_xx) -. (!sum_x ** 2.0) in
    if delta <= 0.0 then invalid_arg "Analysis.Scaling.fit: singular design";
    let slope = ((total *. !sum_xy) -. (!sum_x *. !sum_y)) /. delta in
    let intercept = (!sum_y -. (slope *. !sum_x)) /. total in
    let chi_square = ref 0.0 in
    for index = 0 to n - 1 do
      chi_square := !chi_square +. (weights.(index) *. (y.(index) -. intercept -. (slope *. x.(index))) ** 2.0)
    done;
    let degrees_of_freedom = n - 2 in
    let variance_factor =
      if errors_usable || degrees_of_freedom = 0 then 1.0
      else !chi_square /. float_of_int degrees_of_freedom
    in
    {
      intercept;
      slope;
      slope_standard_error = sqrt (variance_factor *. total /. delta);
      points = n;
      chi_square = !chi_square;
      degrees_of_freedom;
    }
end
