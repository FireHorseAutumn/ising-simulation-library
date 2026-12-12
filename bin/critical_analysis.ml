let exact_tc = 2.269185314213022

type replica_run = {
  size : int;
  temperature : float;
  replica : int;
  seed : int;
  energy_series : float array;
  absolute_magnetization_series : float array;
  magnetization_squared_series : float array;
  moments : Analysis.Moments.t;
  energy_blocking : Analysis.Blocking.summary;
  magnetization_blocking : Analysis.Blocking.summary;
  energy_drift_z : float;
  magnetization_drift_z : float;
  checkpoint : string;
}

type group = {
  size : int;
  temperature : float;
  runs : replica_run array;
  thermodynamics : Analysis.Thermodynamics.summary;
  energy_diagnostics : Analysis.Diagnostics.replica_summary;
  magnetization_diagnostics : Analysis.Diagnostics.replica_summary;
  converged : bool;
  rejection_reasons : string;
}

type reweighted = {
  lattice_size : int;
  replicas : int;
  summary : Analysis.Histogram.summary;
  overlap_reliable : bool;
}

type crossing = {
  small_size : int;
  large_size : int;
  left_temperature : float;
  right_temperature : float;
  temperature : float;
  standard_error : float;
}

type scaling_result = {
  observable : string;
  exponent : float;
  standard_error : float;
  exact_exponent : float;
  fit : Analysis.Scaling.fit;
}

let sizes_text = ref "8,16,32"
let temperatures_text = ref "2.20,2.23,2.25,2.269185314213022,2.29,2.32,2.35"
let replicas = ref 4
let thermalization = ref 2000
let sweeps = ref 10000
let base_seed = ref 20261211
let output_dir = ref "results/ising_critical"
let minimum_ess = ref 200.0
let maximum_rhat = ref 1.05
let maximum_drift_z = ref 3.0
let reweighting_points = ref 4
let code_version = ref "unknown"

let options =
  [
    ("--sizes", Arg.Set_string sizes_text, "Comma-separated square-lattice sizes (default: 8,16,32)");
    ("--temperatures", Arg.Set_string temperatures_text, "Comma-separated temperatures");
    ("--replicas", Arg.Set_int replicas, "Independent replicas per size and temperature (default: 4)");
    ("--thermalization", Arg.Set_int thermalization, "Wolff steps in the equilibration diagnostic window (default: 2000)");
    ("--sweeps", Arg.Set_int sweeps, "Measured Wolff steps per replica (default: 10000)");
    ("--seed", Arg.Set_int base_seed, "Base random seed (default: 20261211)");
    ("--output-dir", Arg.Set_string output_dir, "Empty directory for all generated results");
    ("--minimum-ess", Arg.Set_float minimum_ess, "Minimum effective sample size per diagnostic (default: 200)");
    ("--maximum-rhat", Arg.Set_float maximum_rhat, "Maximum replica Rhat (default: 1.05)");
    ("--maximum-drift-z", Arg.Set_float maximum_drift_z, "Maximum thermalization drift z-score (default: 3)");
    ("--reweighting-points", Arg.Set_int reweighting_points, "Intermediate histogram-reweighted temperatures per simulated interval (default: 4)");
    ("--code-version", Arg.Set_string code_version, "Source revision recorded in experiment.json");
  ]

let parse_list parser text =
  String.split_on_char ',' text
  |> List.map String.trim
  |> List.filter (fun value -> value <> "")
  |> List.map parser

let ensure_directory path =
  let rec create path =
    if path = "" || path = "." || Sys.file_exists path then ()
    else (
      create (Filename.dirname path);
      Unix.mkdir path 0o755)
  in
  create path;
  if not (Sys.is_directory path) then failwith (path ^ ": not a directory")

let prepare_output_directory path =
  if Sys.file_exists path then (
    if not (Sys.is_directory path) then failwith (path ^ ": not a directory");
    if Sys.readdir path <> [||] then
      invalid_arg "critical_analysis: --output-dir must be empty")
  else ensure_directory path;
  ensure_directory (Filename.concat path "checkpoints")

let with_output path write =
  let channel = open_out path in
  Fun.protect ~finally:(fun () -> close_out_noerr channel) (fun () -> write channel)

let output_path name = Filename.concat !output_dir name

let float value = Printf.sprintf "%.17g" value

let timestamp () =
  let time = Unix.gmtime (Unix.time ()) in
  Printf.sprintf "%04d-%02d-%02dT%02d:%02d:%02dZ"
    (time.Unix.tm_year + 1900) (time.Unix.tm_mon + 1) time.Unix.tm_mday
    time.Unix.tm_hour time.Unix.tm_min time.Unix.tm_sec

let write_experiment sizes temperatures generated_at =
  with_output (output_path "experiment.json") (fun channel ->
      let numbers values = String.concat "," (List.map float values) in
      let integers values = String.concat "," (List.map string_of_int values) in
      Printf.fprintf channel "{\n";
      Printf.fprintf channel "  \"model\": \"two_dimensional_zero_field_ising\",\n";
      Printf.fprintf channel "  \"algorithm\": \"wolff\",\n";
      Printf.fprintf channel "  \"code_version\": \"%s\",\n" !code_version;
      Printf.fprintf channel "  \"generated_at\": \"%s\",\n" generated_at;
      Printf.fprintf channel "  \"sizes\": [%s],\n" (integers sizes);
      Printf.fprintf channel "  \"temperatures\": [%s],\n" (numbers temperatures);
      Printf.fprintf channel "  \"replicas\": %d,\n" !replicas;
      Printf.fprintf channel "  \"thermalization_steps\": %d,\n" !thermalization;
      Printf.fprintf channel "  \"measured_steps_per_replica\": %d,\n" !sweeps;
      Printf.fprintf channel "  \"base_seed\": %d,\n" !base_seed;
      Printf.fprintf channel "  \"coupling\": 1.0,\n  \"field\": 0.0,\n";
      Printf.fprintf channel "  \"exact_critical_temperature\": %.17g,\n" exact_tc;
      Printf.fprintf channel "  \"maximum_rhat\": %.17g,\n" !maximum_rhat;
      Printf.fprintf channel "  \"minimum_effective_samples\": %.17g,\n" !minimum_ess;
      Printf.fprintf channel "  \"maximum_thermalization_drift_z\": %.17g,\n" !maximum_drift_z;
      Printf.fprintf channel "  \"block_length_target\": \"ceil(4 * integrated_autocorrelation)\",\n";
      Printf.fprintf channel "  \"minimum_blocks\": 16,\n";
      Printf.fprintf channel "  \"uncertainty_method\": \"delete-one-replica jackknife\",\n";
      Printf.fprintf channel "  \"crossing_uncertainty\": \"linear propagation of Binder jackknife standard errors\",\n";
      Printf.fprintf channel "  \"energy\": \"total energy / N\",\n";
      Printf.fprintf channel "  \"susceptibility\": \"N * <m^2> / T\",\n";
      Printf.fprintf channel "  \"heat_capacity\": \"N * Var(energy_per_spin) / T^2\",\n";
      Printf.fprintf channel "  \"binder_cumulant\": \"1 - <m^4> / (3 * <m^2>^2)\",\n";
      Printf.fprintf channel "  \"histogram_reweighting\": \"nearest accepted single-histogram canonical estimate; energy is converted to total energy\",\n";
      Printf.fprintf channel "  \"reweighting_intermediate_temperatures_per_interval\": %d,\n" !reweighting_points;
      Printf.fprintf channel "  \"reweighting_minimum_effective_samples\": %.17g,\n" !minimum_ess;
      Printf.fprintf channel "  \"scaling_temperature\": %.17g\n" exact_tc;
      Printf.fprintf channel "}\n")

let simulate_replica size temperature temperature_index replica =
  let model = Ising.Model.create ~width:size ~height:size ~j:1.0 ~field:0.0 in
  let seed = !base_seed + (size * 1000003) + (temperature_index * 10007) + (replica * 101) in
  let state = Ising.State.create model ~seed () in
  let site_count = float_of_int (size * size) in
  let thermal_energy = Array.make !thermalization 0.0 in
  let thermal_magnetization = Array.make !thermalization 0.0 in
  for step = 0 to !thermalization - 1 do
    Ising.Wolff.step state ~temperature;
    thermal_energy.(step) <- state.Ising.energy /. site_count;
    let magnetization = float_of_int state.Ising.magnetization /. site_count in
    thermal_magnetization.(step) <- magnetization *. magnetization
  done;
  let energy_series = Array.make !sweeps 0.0 in
  let absolute_magnetization = Array.make !sweeps 0.0 in
  let magnetization_squared_series = Array.make !sweeps 0.0 in
  for step = 0 to !sweeps - 1 do
    Ising.Wolff.step state ~temperature;
    energy_series.(step) <- state.Ising.energy /. site_count;
    let magnetization = float_of_int state.Ising.magnetization /. site_count in
    absolute_magnetization.(step) <- abs_float magnetization;
    magnetization_squared_series.(step) <- magnetization *. magnetization
  done;
  let checkpoint =
    Filename.concat !output_dir
      (Printf.sprintf "checkpoints/L%d_T%.9f_R%02d.chk" size temperature (replica + 1))
  in
  Ising.Checkpoint.save checkpoint state ~step:(!thermalization + !sweeps);
  {
    size;
    temperature;
    replica;
    seed;
    energy_series;
    absolute_magnetization_series = absolute_magnetization;
    magnetization_squared_series;
    moments =
      Analysis.Moments.of_series ~energy:energy_series ~absolute_magnetization
        ~magnetization_squared:magnetization_squared_series;
    energy_blocking = Analysis.Blocking.summarize energy_series;
    magnetization_blocking = Analysis.Blocking.summarize magnetization_squared_series;
    energy_drift_z = Analysis.Diagnostics.drift_z thermal_energy;
    magnetization_drift_z = Analysis.Diagnostics.drift_z thermal_magnetization;
    checkpoint;
  }

let simulate_group size temperature temperature_index =
  let runs =
    Array.init !replicas (fun replica ->
        Printf.printf "running L=%d T=%.9f replica=%d/%d\n%!" size temperature
          (replica + 1) !replicas;
        simulate_replica size temperature temperature_index replica)
  in
  let energy_diagnostics =
    Analysis.Diagnostics.replicas (Array.map (fun run -> run.energy_series) runs)
  in
  let magnetization_diagnostics =
    Analysis.Diagnostics.replicas
      (Array.map (fun run -> run.magnetization_squared_series) runs)
  in
  let reasons = ref [] in
  let reject condition message = if condition then reasons := message :: !reasons in
  Array.iter
    (fun run ->
      reject (not run.energy_blocking.Analysis.Blocking.reliable) "energy blocking";
      reject (not run.magnetization_blocking.Analysis.Blocking.reliable) "magnetization blocking";
      reject
        (not (Ising.Model.finite run.energy_drift_z)
        || run.energy_drift_z > !maximum_drift_z)
        "energy drift";
      reject
        (not (Ising.Model.finite run.magnetization_drift_z)
        || run.magnetization_drift_z > !maximum_drift_z)
        "magnetization drift")
    runs;
  reject
    (not (Ising.Model.finite energy_diagnostics.Analysis.Diagnostics.rhat)
    || energy_diagnostics.Analysis.Diagnostics.rhat > !maximum_rhat)
    "energy Rhat";
  reject
    (not (Ising.Model.finite magnetization_diagnostics.Analysis.Diagnostics.rhat)
    || magnetization_diagnostics.Analysis.Diagnostics.rhat > !maximum_rhat)
    "magnetization Rhat";
  reject
    (energy_diagnostics.Analysis.Diagnostics.effective_samples < !minimum_ess)
    "energy ESS";
  reject
    (magnetization_diagnostics.Analysis.Diagnostics.effective_samples < !minimum_ess)
    "magnetization ESS";
  let rejection_reasons = String.concat ";" (List.rev !reasons) in
  let thermodynamics =
    Analysis.Thermodynamics.summarize ~size:(size * size) ~temperature
      (Array.map (fun run -> run.moments) runs)
  in
  {
    size;
    temperature;
    runs;
    thermodynamics;
    energy_diagnostics;
    magnetization_diagnostics;
    converged = rejection_reasons = "";
    rejection_reasons;
  }

let write_replicas groups =
  with_output (output_path "replicas.csv") (fun channel ->
      output_string channel
        "size,temperature,replica,seed,thermalization_steps,measured_steps,samples,energy_mean,energy_tau,energy_block_size,energy_blocks,energy_block_stderr,energy_drift_z,magnetization_squared_mean,magnetization_tau,magnetization_block_size,magnetization_blocks,magnetization_block_stderr,magnetization_drift_z,checkpoint\n";
      List.iter
        (fun group ->
          Array.iter
            (fun run ->
              let energy = run.energy_blocking in
              let magnetization = run.magnetization_blocking in
              Printf.fprintf channel "%d,%.17g,%d,%d,%d,%d,%d,%.17g,%.17g,%d,%d,%.17g,%.17g,%.17g,%.17g,%d,%d,%.17g,%.17g,%s\n"
                run.size run.temperature (run.replica + 1) run.seed !thermalization !sweeps
                energy.samples energy.mean energy.integrated_autocorrelation energy.block_size
                energy.blocks energy.standard_error run.energy_drift_z
                run.moments.magnetization_squared magnetization.integrated_autocorrelation
                magnetization.block_size magnetization.blocks magnetization.standard_error
                run.magnetization_drift_z
                (Filename.concat "checkpoints" (Filename.basename run.checkpoint)))
            group.runs)
        groups)

let write_observables groups =
  with_output (output_path "observables.csv") (fun channel ->
      output_string channel
        "size,temperature,replicas,samples_per_replica,converged,rejection_reasons,energy_rhat,energy_ess,energy_max_tau,magnetization_rhat,magnetization_ess,magnetization_max_tau,energy_per_spin,energy_stderr,abs_magnetization,abs_magnetization_stderr,susceptibility,susceptibility_stderr,heat_capacity,heat_capacity_stderr,binder_cumulant,binder_stderr\n";
      List.iter
        (fun group ->
          let summary = group.thermodynamics in
          let energy = group.energy_diagnostics in
          let magnetization = group.magnetization_diagnostics in
          Printf.fprintf channel "%d,%.17g,%d,%d,%B,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n"
            group.size group.temperature (Array.length group.runs) !sweeps group.converged
            group.rejection_reasons energy.rhat energy.effective_samples
            energy.maximum_autocorrelation magnetization.rhat magnetization.effective_samples
            magnetization.maximum_autocorrelation summary.energy.mean
            summary.energy.standard_error summary.absolute_magnetization.mean
            summary.absolute_magnetization.standard_error summary.susceptibility.mean
            summary.susceptibility.standard_error summary.heat_capacity.mean
            summary.heat_capacity.standard_error summary.binder_cumulant.mean
            summary.binder_cumulant.standard_error)
        groups)

let find_group groups size temperature =
  List.find
    (fun (group : group) ->
      group.size = size && abs_float (group.temperature -. temperature) < 1e-12)
    groups

let reweighting_temperatures temperatures =
  let rec build = function
    | left :: (right :: _ as rest) ->
        let interior =
          List.init !reweighting_points (fun index ->
              left
              +. ((right -. left) *. float_of_int (index + 1)
                 /. float_of_int (!reweighting_points + 1)))
        in
        (left :: interior) @ build rest
    | last -> last
  in
  build temperatures |> List.sort_uniq compare

let nearest_group groups size temperature =
  List.filter (fun (group : group) -> group.size = size) groups
  |> List.sort (fun (left : group) (right : group) ->
         compare
           (abs_float (left.temperature -. temperature), left.temperature)
           (abs_float (right.temperature -. temperature), right.temperature))
  |> function
  | [] -> None
  | group :: _ -> Some group

let calculate_reweighting groups sizes temperatures =
  List.concat_map
    (fun size ->
      List.filter_map
        (fun target_temperature ->
          match nearest_group groups size target_temperature with
          | Some group when group.converged ->
              let replicas =
                Array.map
                  (fun run ->
                    {
                      Analysis.Histogram.energy = run.energy_series;
                      absolute_magnetization = run.absolute_magnetization_series;
                      magnetization_squared = run.magnetization_squared_series;
                    })
                  group.runs
              in
              let summary =
                Analysis.Histogram.summarize ~size:(size * size)
                  ~source_temperature:group.temperature ~target_temperature replicas
              in
              let overlap_reliable =
                Ising.Model.finite summary.effective_samples
                && summary.effective_samples >= !minimum_ess
              in
              Some
                {
                  lattice_size = size;
                  replicas = Array.length group.runs;
                  summary;
                  overlap_reliable;
                }
          | _ -> None)
        temperatures)
    sizes

let write_reweighting reweighted =
  with_output (output_path "reweighting.csv") (fun channel ->
      output_string channel
        "size,source_temperature,target_temperature,replicas,samples,effective_samples,effective_sample_fraction,overlap_reliable,energy_per_spin,energy_stderr,abs_magnetization,abs_magnetization_stderr,susceptibility,susceptibility_stderr,heat_capacity,heat_capacity_stderr,binder_cumulant,binder_stderr\n";
      List.iter
        (fun result ->
          let summary = result.summary.thermodynamics in
          Printf.fprintf channel "%d,%.17g,%.17g,%d,%d,%.17g,%.17g,%B,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n"
            result.lattice_size result.summary.source_temperature result.summary.target_temperature
            result.replicas result.summary.samples result.summary.effective_samples
            result.summary.effective_sample_fraction result.overlap_reliable
            summary.energy.mean summary.energy.standard_error
            summary.absolute_magnetization.mean summary.absolute_magnetization.standard_error
            summary.susceptibility.mean summary.susceptibility.standard_error
            summary.heat_capacity.mean summary.heat_capacity.standard_error
            summary.binder_cumulant.mean summary.binder_cumulant.standard_error)
        reweighted)

let calculate_crossings groups sizes temperatures =
  let results = ref [] in
  let rec adjacent_sizes = function
    | small :: (large :: _ as rest) ->
        for index = 0 to List.length temperatures - 2 do
          let left_temperature = List.nth temperatures index in
          let right_temperature = List.nth temperatures (index + 1) in
          let small_left = find_group groups small left_temperature in
          let small_right = find_group groups small right_temperature in
          let large_left = find_group groups large left_temperature in
          let large_right = find_group groups large right_temperature in
          if small_left.converged && small_right.converged && large_left.converged
             && large_right.converged
          then (
            let left_difference =
              small_left.thermodynamics.binder_cumulant.mean
              -. large_left.thermodynamics.binder_cumulant.mean
            in
            let right_difference =
              small_right.thermodynamics.binder_cumulant.mean
              -. large_right.thermodynamics.binder_cumulant.mean
            in
            match Analysis.interpolate_crossing left_temperature right_temperature left_difference right_difference with
            | None -> ()
            | Some temperature ->
                let standard_error =
                  Analysis.crossing_standard_error ~left_temperature ~right_temperature
                    ~small_left:small_left.thermodynamics.binder_cumulant.mean
                    ~small_left_error:small_left.thermodynamics.binder_cumulant.standard_error
                    ~small_right:small_right.thermodynamics.binder_cumulant.mean
                    ~small_right_error:small_right.thermodynamics.binder_cumulant.standard_error
                    ~large_left:large_left.thermodynamics.binder_cumulant.mean
                    ~large_left_error:large_left.thermodynamics.binder_cumulant.standard_error
                    ~large_right:large_right.thermodynamics.binder_cumulant.mean
                    ~large_right_error:large_right.thermodynamics.binder_cumulant.standard_error
                in
                results :=
                  {
                    small_size = small;
                    large_size = large;
                    left_temperature;
                    right_temperature;
                    temperature;
                    standard_error;
                  }
                  :: !results)
        done;
        adjacent_sizes rest
    | _ -> ()
  in
  adjacent_sizes sizes;
  List.rev !results

let write_crossings crossings =
  with_output (output_path "binder_crossings.csv") (fun channel ->
      output_string channel
        "small_size,large_size,left_temperature,right_temperature,crossing_temperature,crossing_stderr\n";
      List.iter
        (fun crossing ->
          Printf.fprintf channel "%d,%d,%.17g,%.17g,%.17g,%.17g\n"
            crossing.small_size crossing.large_size crossing.left_temperature
            crossing.right_temperature crossing.temperature crossing.standard_error)
        crossings)

let calculate_scaling groups =
  let accepted =
    List.filter
      (fun group -> group.converged && abs_float (group.temperature -. exact_tc) < 1e-12)
      groups
    |> List.sort (fun left right -> compare left.size right.size)
  in
  if List.length accepted < 2 then []
  else
    let x = Array.of_list (List.map (fun group -> log (float_of_int group.size)) accepted) in
    let fit_one observable exact_exponent sign selector error_selector =
      let y = Array.of_list (List.map (fun group -> log (selector group)) accepted) in
      let standard_errors =
        Array.of_list
          (List.map
             (fun group -> abs_float (error_selector group /. selector group))
             accepted)
      in
      let fit = Analysis.Scaling.fit ~x ~y ~standard_errors in
      {
        observable;
        exponent = sign *. fit.slope;
        standard_error = fit.slope_standard_error;
        exact_exponent;
        fit;
      }
    in
    [
      fit_one "gamma_over_nu" 1.75 1.0
        (fun group -> group.thermodynamics.susceptibility.mean)
        (fun group -> group.thermodynamics.susceptibility.standard_error);
      fit_one "beta_over_nu" 0.125 (-1.0)
        (fun group -> group.thermodynamics.absolute_magnetization.mean)
        (fun group -> group.thermodynamics.absolute_magnetization.standard_error);
    ]

let write_scaling scaling =
  with_output (output_path "scaling.csv") (fun channel ->
      output_string channel
        "observable,points,exponent,exponent_stderr,exact_exponent,chi_square,degrees_of_freedom\n";
      List.iter
        (fun result ->
          Printf.fprintf channel "%s,%d,%.17g,%.17g,%.17g,%.17g,%d\n" result.observable
            result.fit.points result.exponent result.standard_error result.exact_exponent
            result.fit.chi_square result.fit.degrees_of_freedom)
        scaling)

let write_summary groups crossings scaling reweighted =
  with_output (output_path "summary.txt") (fun channel ->
      let accepted = List.length (List.filter (fun group -> group.converged) groups) in
      Printf.fprintf channel "2D zero-field Ising critical analysis\n";
      Printf.fprintf channel "Algorithm: Wolff\nReplicas: %d\nThermalization steps: %d\nMeasured steps per replica: %d\n"
        !replicas !thermalization !sweeps;
      Printf.fprintf channel "Accepted groups: %d/%d\n" accepted (List.length groups);
      Printf.fprintf channel "Exact critical temperature: %.17g\n" exact_tc;
      Printf.fprintf channel "Uncertainty method: delete-one-replica jackknife\n";
      Printf.fprintf channel "\nBinder crossings\n";
      if crossings = [] then output_string channel "No accepted crossings.\n"
      else (
        List.iter
          (fun crossing ->
            Printf.fprintf channel "L=%d with L=%d: Tc=%.17g stderr=%.17g bracket=[%.17g,%.17g]\n"
              crossing.small_size crossing.large_size crossing.temperature
              crossing.standard_error crossing.left_temperature crossing.right_temperature)
          crossings;
        let mean =
          List.fold_left (fun total crossing -> total +. crossing.temperature) 0.0 crossings
          /. float_of_int (List.length crossings)
        in
        let standard_error =
          List.fold_left
            (fun maximum (crossing : crossing) ->
              if Ising.Model.finite crossing.standard_error then
                max maximum crossing.standard_error
              else infinity)
            0.0 crossings
        in
        Printf.fprintf channel "Mean crossing Tc: %.17g\n" mean;
        Printf.fprintf channel "Conservative crossing stderr: %.17g\n" standard_error;
        Printf.fprintf channel "Difference from exact Tc: %.17g\n" (mean -. exact_tc));
      Printf.fprintf channel "\nScaling at the exact critical temperature\n";
      if scaling = [] then output_string channel "Insufficient accepted groups for scaling fits.\n"
      else
        List.iter
          (fun result ->
            Printf.fprintf channel "%s=%.17g stderr=%.17g exact=%.17g points=%d chi_square=%.17g dof=%d\n"
              result.observable result.exponent result.standard_error result.exact_exponent
              result.fit.points result.fit.chi_square result.fit.degrees_of_freedom)
          scaling;
      let reliable_reweighting =
        List.length (List.filter (fun result -> result.overlap_reliable) reweighted)
      in
      Printf.fprintf channel "\nHistogram reweighting\n";
      Printf.fprintf channel "Overlap-reliable estimates: %d/%d\nMinimum effective samples: %.17g\n"
        reliable_reweighting (List.length reweighted) !minimum_ess;
      let rejected = List.filter (fun group -> not group.converged) groups in
      if rejected <> [] then (
        Printf.fprintf channel "\nRejected groups\n";
        List.iter
          (fun group ->
            Printf.fprintf channel "L=%d T=%.17g: %s\n" group.size group.temperature
              group.rejection_reasons)
          rejected))

let () =
  Arg.parse options
    (fun argument -> raise (Arg.Bad ("unexpected argument: " ^ argument)))
    "Usage: critical_analysis [OPTIONS]";
  let sizes = parse_list int_of_string !sizes_text |> List.sort_uniq compare in
  let temperatures = parse_list float_of_string !temperatures_text |> List.sort_uniq compare in
  if sizes = [] || List.exists (fun size -> size < 2) sizes then
    raise (Arg.Bad "--sizes must contain integers of at least 2");
  if temperatures = []
     || List.exists (fun value -> not (Ising.Model.finite value) || value <= 0.0) temperatures
  then raise (Arg.Bad "--temperatures must contain positive finite values");
  if !replicas < 2 then raise (Arg.Bad "--replicas must be at least 2");
  if !thermalization < 4 then raise (Arg.Bad "--thermalization must be at least 4");
  if !sweeps < 32 then raise (Arg.Bad "--sweeps must be at least 32");
  if not (Ising.Model.finite !minimum_ess) || !minimum_ess <= 0.0 then
    raise (Arg.Bad "--minimum-ess must be positive and finite");
  if not (Ising.Model.finite !maximum_rhat) || !maximum_rhat < 1.0 then
    raise (Arg.Bad "--maximum-rhat must be at least 1");
  if not (Ising.Model.finite !maximum_drift_z) || !maximum_drift_z <= 0.0 then
    raise (Arg.Bad "--maximum-drift-z must be positive and finite");
  if !reweighting_points < 0 then
    raise (Arg.Bad "--reweighting-points must be nonnegative");
  prepare_output_directory !output_dir;
  let generated_at = timestamp () in
  write_experiment sizes temperatures generated_at;
  let groups =
    List.concat_map
      (fun size -> List.mapi (fun index temperature -> simulate_group size temperature index) temperatures)
      sizes
  in
  let crossings = calculate_crossings groups sizes temperatures in
  let scaling = calculate_scaling groups in
  let reweighted =
    calculate_reweighting groups sizes (reweighting_temperatures temperatures)
  in
  write_replicas groups;
  write_observables groups;
  write_reweighting reweighted;
  write_crossings crossings;
  write_scaling scaling;
  write_summary groups crossings scaling reweighted;
  Printf.printf "results=%s\naccepted_groups=%d/%d\nbinder_crossings=%d\nreweighted_estimates=%d\n"
    !output_dir
    (List.length (List.filter (fun group -> group.converged) groups))
    (List.length groups) (List.length crossings) (List.length reweighted)
