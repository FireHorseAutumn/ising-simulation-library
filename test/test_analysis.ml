let check condition message = if not condition then failwith message

let close ?(tolerance = 1e-10) expected actual message =
  if abs_float (expected -. actual) > tolerance then
    failwith
      (Printf.sprintf "%s: expected %.17g, got %.17g" message expected actual)

type exact_ensemble = {
  energy : float array;
  absolute_magnetization : float array;
  magnetization_squared : float array;
  probabilities : float array;
  moments : Analysis.Moments.t;
}

let exact_square_2x2 temperature =
  let model = Ising.Model.create ~width:2 ~height:2 ~j:1.0 ~field:0.0 in
  let energy = Array.make 16 0.0 in
  let absolute_magnetization = Array.make 16 0.0 in
  let magnetization_squared = Array.make 16 0.0 in
  for configuration = 0 to 15 do
    let spins =
      Array.init 4 (fun index -> if configuration land (1 lsl index) = 0 then -1 else 1)
    in
    let state = Ising.State.create model ~seed:0 ~initial:(`Spins spins) () in
    let magnetization = float_of_int state.Ising.magnetization /. 4.0 in
    energy.(configuration) <- state.Ising.energy /. 4.0;
    absolute_magnetization.(configuration) <- abs_float magnetization;
    magnetization_squared.(configuration) <- magnetization *. magnetization
  done;
  let minimum_energy = Array.fold_left min energy.(0) energy in
  let scaled =
    Array.map (fun value -> exp (-4.0 *. (value -. minimum_energy) /. temperature)) energy
  in
  let total = Array.fold_left ( +. ) 0.0 scaled in
  let probabilities = Array.map (fun value -> value /. total) scaled in
  let moments =
    Analysis.Moments.of_weighted_series ~weights:probabilities ~energy
      ~absolute_magnetization ~magnetization_squared
  in
  { energy; absolute_magnetization; magnetization_squared; probabilities; moments }

let test_histogram_exact () =
  let source_temperature = 2.0 in
  let target_temperature = 2.5 in
  let source = exact_square_2x2 source_temperature in
  let target = exact_square_2x2 target_temperature in
  let total_energy = Array.map (fun value -> 4.0 *. value) source.energy in
  let weighting =
    Analysis.Histogram.weights ~base_weights:source.probabilities ~source_temperature
      ~target_temperature ~energy:total_energy ()
  in
  Array.iteri
    (fun index expected -> close expected weighting.Analysis.Histogram.normalized.(index)
        (Printf.sprintf "target configuration weight %d" index))
    target.probabilities;
  let expected_ess =
    1.0 /. Array.fold_left (fun total value -> total +. (value *. value)) 0.0 target.probabilities
  in
  close expected_ess weighting.Analysis.Histogram.effective_samples "exact reweighting ESS";
  let moments =
    Analysis.Moments.of_weighted_series ~weights:weighting.normalized ~energy:source.energy
      ~absolute_magnetization:source.absolute_magnetization
      ~magnetization_squared:source.magnetization_squared
  in
  let expected = Analysis.Thermodynamics.estimate ~size:4 ~temperature:target_temperature target.moments in
  let actual = Analysis.Thermodynamics.estimate ~size:4 ~temperature:target_temperature moments in
  close expected.Analysis.Thermodynamics.energy actual.Analysis.Thermodynamics.energy
    "reweighted exact energy";
  close expected.Analysis.Thermodynamics.absolute_magnetization
    actual.Analysis.Thermodynamics.absolute_magnetization "reweighted exact magnetization";
  close expected.Analysis.Thermodynamics.susceptibility actual.Analysis.Thermodynamics.susceptibility
    "reweighted exact susceptibility";
  close expected.Analysis.Thermodynamics.heat_capacity actual.Analysis.Thermodynamics.heat_capacity
    "reweighted exact heat capacity";
  close expected.Analysis.Thermodynamics.binder_cumulant actual.Analysis.Thermodynamics.binder_cumulant
    "reweighted exact Binder cumulant";
  let identity =
    Analysis.Histogram.weights ~source_temperature ~target_temperature:source_temperature
      ~energy:total_energy ()
  in
  Array.iter (fun weight -> close (1.0 /. 16.0) weight "identity histogram weight") identity.normalized;
  close 16.0 identity.Analysis.Histogram.effective_samples "identity histogram ESS";
  let rejected =
    try
      ignore
        (Analysis.Histogram.weights ~base_weights:(Array.make 16 0.0) ~source_temperature
           ~target_temperature ~energy:total_energy ());
      false
    with Invalid_argument _ -> true
  in
  check rejected "all-zero histogram was accepted"

let test_histogram_sampling () =
  let source_temperature = 2.0 in
  let target_temperature = 2.1 in
  let model = Ising.Model.create ~width:2 ~height:2 ~j:1.0 ~field:0.0 in
  let replicas =
    Array.init 4 (fun replica ->
        let state = Ising.State.create model ~seed:(7300 + replica) () in
        for _ = 1 to 1000 do
          Ising.Metropolis.sweep state ~temperature:source_temperature
        done;
        let sample_count = 10000 in
        let energy = Array.make sample_count 0.0 in
        let absolute_magnetization = Array.make sample_count 0.0 in
        let magnetization_squared = Array.make sample_count 0.0 in
        for sample = 0 to sample_count - 1 do
          Ising.Metropolis.sweep state ~temperature:source_temperature;
          let magnetization = float_of_int state.Ising.magnetization /. 4.0 in
          energy.(sample) <- state.Ising.energy /. 4.0;
          absolute_magnetization.(sample) <- abs_float magnetization;
          magnetization_squared.(sample) <- magnetization *. magnetization
        done;
        { Analysis.Histogram.energy; absolute_magnetization; magnetization_squared })
  in
  let identity =
    Analysis.Histogram.summarize ~size:4 ~source_temperature
      ~target_temperature:source_temperature replicas
  in
  close ~tolerance:1e-8 40000.0 identity.Analysis.Histogram.effective_samples "pooled identity ESS";
  close 1.0 identity.Analysis.Histogram.effective_sample_fraction "pooled identity ESS fraction";
  let ordinary =
    Analysis.Thermodynamics.summarize ~size:4 ~temperature:source_temperature
      (Array.map
         (fun (replica : Analysis.Histogram.replica) ->
           Analysis.Moments.of_series ~energy:replica.energy
             ~absolute_magnetization:replica.absolute_magnetization
             ~magnetization_squared:replica.magnetization_squared)
         replicas)
  in
  close ordinary.Analysis.Thermodynamics.energy.mean identity.thermodynamics.energy.mean
    "identity reweighted energy";
  close ordinary.Analysis.Thermodynamics.energy.standard_error
    identity.thermodynamics.energy.standard_error "identity reweighted jackknife";
  let summary =
    Analysis.Histogram.summarize ~size:4 ~source_temperature ~target_temperature replicas
  in
  check
    (summary.Analysis.Histogram.effective_samples > 1000.0
    && summary.Analysis.Histogram.effective_samples < 40000.0)
    "nearby reweighting has unexpected overlap";
  let target = exact_square_2x2 target_temperature in
  let expected = Analysis.Thermodynamics.estimate ~size:4 ~temperature:target_temperature target.moments in
  let compare label expected (actual : Analysis.Thermodynamics.value) =
    let tolerance = max 0.03 (8.0 *. actual.standard_error) in
    let difference = abs_float (expected -. actual.mean) in
    if not (Ising.Model.finite difference) || difference > tolerance then
      failwith
        (Printf.sprintf
           "%s: exact %.17g, reweighted %.17g, stderr %.17g, difference %.17g"
           label expected actual.mean actual.standard_error difference)
  in
  compare "sampled reweighted energy" expected.Analysis.Thermodynamics.energy summary.thermodynamics.energy;
  compare "sampled reweighted magnetization" expected.Analysis.Thermodynamics.absolute_magnetization
    summary.thermodynamics.absolute_magnetization;
  compare "sampled reweighted susceptibility" expected.Analysis.Thermodynamics.susceptibility
    summary.thermodynamics.susceptibility;
  compare "sampled reweighted heat capacity" expected.Analysis.Thermodynamics.heat_capacity
    summary.thermodynamics.heat_capacity;
  compare "sampled reweighted Binder cumulant" expected.Analysis.Thermodynamics.binder_cumulant
    summary.thermodynamics.binder_cumulant

let test_blocking () =
  let summary = Analysis.Blocking.summarize (Array.make 1000 2.5) in
  close 2.5 summary.Analysis.Blocking.mean "block mean";
  close 0.0 summary.Analysis.Blocking.standard_error "constant block error";
  check summary.Analysis.Blocking.reliable "constant series has enough blocks";
  check (summary.Analysis.Blocking.blocks = 250) "constant series block count";
  let short = Analysis.Blocking.summarize (Array.init 20 float_of_int) in
  check (not short.Analysis.Blocking.reliable) "short series marked reliable";
  let correlated = Array.make 4096 0.0 in
  for index = 1 to 4095 do
    correlated.(index) <- (0.95 *. correlated.(index - 1)) +. sin (float_of_int index)
  done;
  let correlated_summary = Analysis.Blocking.summarize correlated in
  check (correlated_summary.Analysis.Blocking.block_size > 1) "correlation did not increase blocks";
  check correlated_summary.Analysis.Blocking.reliable "correlated series lacks blocks"

let test_diagnostics () =
  let series =
    Array.init 4 (fun _ -> Array.init 1000 (fun index -> sin (float_of_int index)))
  in
  let summary = Analysis.Diagnostics.replicas series in
  close ~tolerance:0.01 1.0 summary.Analysis.Diagnostics.rhat "matching-replica Rhat";
  check (summary.Analysis.Diagnostics.effective_samples > 100.0) "matching-replica ESS";
  let separated = Array.init 4 (fun replica -> Array.make 1000 (float_of_int replica)) in
  let separated_summary = Analysis.Diagnostics.replicas separated in
  check
    (not (Ising.Model.finite separated_summary.Analysis.Diagnostics.rhat))
    "separated replicas have finite Rhat";
  close 0.0 (Analysis.Diagnostics.drift_z (Array.make 1000 1.0)) "constant drift";
  let step = Array.init 1000 (fun index -> if index < 500 then 0.0 else 1.0) in
  check (Analysis.Diagnostics.drift_z step > 3.0) "step drift was missed"

let test_thermodynamics () =
  let replicas =
    Array.make 4
      {
        Analysis.Moments.samples = 100;
        energy = -1.0;
        energy_squared = 2.0;
        absolute_magnetization = 0.5;
        magnetization_squared = 0.25;
        magnetization_fourth = 0.0625;
      }
  in
  let summary = Analysis.Thermodynamics.summarize ~size:4 ~temperature:2.0 replicas in
  close (-1.0) summary.Analysis.Thermodynamics.energy.mean "energy estimate";
  close 0.5 summary.Analysis.Thermodynamics.absolute_magnetization.mean "magnetization estimate";
  close 0.5 summary.Analysis.Thermodynamics.susceptibility.mean "susceptibility estimate";
  close 1.0 summary.Analysis.Thermodynamics.heat_capacity.mean "heat-capacity estimate";
  close (2.0 /. 3.0) summary.Analysis.Thermodynamics.binder_cumulant.mean "Binder estimate";
  close 0.0 summary.Analysis.Thermodynamics.binder_cumulant.standard_error "constant jackknife error";
  replicas.(0) <- { replicas.(0) with Analysis.Moments.energy = -0.5 };
  let varied = Analysis.Thermodynamics.summarize ~size:4 ~temperature:2.0 replicas in
  check
    (varied.Analysis.Thermodynamics.energy.standard_error > 0.0)
    "varying replicas have zero jackknife error"

let test_crossing_and_scaling () =
  let crossing = Analysis.interpolate_crossing 2.0 2.5 0.1 (-0.1) in
  match crossing with
  | None -> failwith "known crossing was missed"
  | Some temperature ->
      close 2.25 temperature "crossing interpolation";
      let crossing_error =
        Analysis.crossing_standard_error ~left_temperature:2.0 ~right_temperature:2.5
          ~small_left:0.6 ~small_left_error:0.01 ~small_right:0.5
          ~small_right_error:0.01 ~large_left:0.5 ~large_left_error:0.01
          ~large_right:0.6 ~large_right_error:0.01
      in
      close 0.025 crossing_error "crossing error propagation";
      check
        (Analysis.interpolate_crossing 2.0 2.5 0.1 0.2 = None)
        "same-sign bracket produced a crossing";
      let sizes = [| 8.0; 16.0; 32.0; 64.0 |] in
      let x = Array.map log sizes in
      let y = Array.map (fun size -> 0.3 +. (1.75 *. log size)) sizes in
      let fit = Analysis.Scaling.fit ~x ~y ~standard_errors:(Array.make 4 0.01) in
      close ~tolerance:1e-9 1.75 fit.Analysis.Scaling.slope "scaling exponent";
      close ~tolerance:1e-9 0.3 fit.Analysis.Scaling.intercept "scaling intercept";
      check (fit.Analysis.Scaling.degrees_of_freedom = 2) "scaling degrees of freedom"

let () =
  test_blocking ();
  test_diagnostics ();
  test_thermodynamics ();
  test_histogram_exact ();
  test_histogram_sampling ();
  test_crossing_and_scaling ();
  print_endline "OCaml statistical-analysis checks passed"
