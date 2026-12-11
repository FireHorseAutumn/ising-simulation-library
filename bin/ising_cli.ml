let width = ref 4
let height = ref 4
let j = ref 1.0
let field = ref 0.0
let temperature = ref 2.269
let temperature_explicit = ref false
let seed = ref 42
let thermalization = ref 1000
let sweeps = ref 5000
let sample_interval = ref 1
let algorithm = ref "metropolis"
let initial = ref "hot"
let graph_file = ref ""
let output = ref ""
let checkpoint = ref ""
let resume = ref ""

let options =
  [
    ("--width", Arg.Set_int width, "Square-lattice width (default: 4)");
    ("--height", Arg.Set_int height, "Square-lattice height (default: 4)");
    ("--j", Arg.Set_float j, "Uniform square-lattice coupling (default: 1.0)");
    ("--field", Arg.Set_float field, "Uniform square-lattice field (default: 0.0)");
    ( "--temperature",
      Arg.Float (fun value ->
          temperature := value;
          temperature_explicit := true),
      "Temperature in k_B units; overrides a model-file value" );
    ("--seed", Arg.Set_int seed, "Random seed for a new run (default: 42)");
    ("--thermalization", Arg.Set_int thermalization, "Unsampled update steps (default: 1000)");
    ("--sweeps", Arg.Set_int sweeps, "Measured Metropolis sweeps or Wolff clusters (default: 5000)");
    ("--sample-interval", Arg.Set_int sample_interval, "Update steps between samples");
    ("--algorithm", Arg.Set_string algorithm, "metropolis or wolff");
    ("--initial", Arg.Set_string initial, "hot, up, or down (default: hot)");
    ("--graph", Arg.Set_string graph_file, "Load a square or arbitrary model file");
    ("--output", Arg.Set_string output, "Write sampled observables to this CSV file");
    ("--checkpoint", Arg.Set_string checkpoint, "Save the final state to this file");
    ("--resume", Arg.Set_string resume, "Resume model, spins, and RNG state from a checkpoint");
  ]

let positive name value =
  if value <= 0 then raise (Arg.Bad (name ^ " must be positive"))

let nonnegative name value =
  if value < 0 then raise (Arg.Bad (name ^ " must be nonnegative"))

let uniform values =
  if Array.length values = 0 then None
  else
    let first = values.(0) in
    if Array.for_all (fun value -> value = first) values then Some first else None

let print_model model =
  (match model.Ising.kind with
  | Ising.Square (width, height) ->
      Printf.printf "shape=square\nwidth=%d\nheight=%d\n" width height
  | Ising.Arbitrary -> print_endline "shape=arbitrary");
  let coupling =
    match uniform model.Ising.couplings with
    | Some value -> Printf.sprintf "%.17g" value
    | None -> "nonuniform"
  in
  let field =
    match uniform model.Ising.fields with
    | Some value -> Printf.sprintf "%.17g" value
    | None -> "nonuniform"
  in
  Printf.printf "size=%d\nbonds=%d\nj=%s\nfield=%s\n"
    (Ising.Model.size model) (Ising.Model.bond_count model) coupling field

let () =
  Arg.parse options
    (fun argument -> raise (Arg.Bad ("unexpected argument: " ^ argument)))
    "Usage: ising_cli [OPTIONS]";
  positive "--sweeps" !sweeps;
  positive "--sample-interval" !sample_interval;
  nonnegative "--thermalization" !thermalization;
  if not (Ising.Model.finite !temperature) || !temperature <= 0.0 then
    raise (Arg.Bad "--temperature must be positive and finite");
  let create_state model =
    let initial_state =
      match String.lowercase_ascii !initial with
      | "hot" -> `Hot
      | "up" -> `Cold 1
      | "down" -> `Cold (-1)
      | value -> raise (Arg.Bad ("unknown initial state: " ^ value))
    in
    (Ising.State.create model ~seed:!seed ~initial:initial_state (), 0)
  in
  let state, starting_step =
    match (!resume, !graph_file) with
    | "", "" ->
        create_state
          (Ising.Model.create ~width:!width ~height:!height ~j:!j ~field:!field)
    | "", path ->
        let model, file_temperature = Ising.Model_file.load path in
        if not !temperature_explicit then temperature := file_temperature;
        create_state model
    | path, "" -> Ising.Checkpoint.load path
    | _, _ -> raise (Arg.Bad "--graph and --resume are mutually exclusive")
  in
  if not (Ising.Model.finite !temperature) || !temperature <= 0.0 then
    raise (Arg.Bad "--temperature must be positive and finite");
  let sweep =
    match String.lowercase_ascii !algorithm with
    | "metropolis" -> Ising.Metropolis.sweep
    | "wolff" -> Ising.Wolff.step
    | value -> raise (Arg.Bad ("unknown algorithm: " ^ value))
  in
  let output_channel = if !output = "" then None else Some (open_out !output) in
  let close_output () =
    match output_channel with
    | None -> ()
    | Some channel -> close_out_noerr channel
  in
  Fun.protect ~finally:close_output (fun () ->
      (match output_channel with
      | None -> ()
      | Some channel ->
          output_string channel
            "step,energy,magnetization,energy_per_spin,magnetization_per_spin\n");
      let step = ref starting_step in
      let run_sweep () =
        sweep state ~temperature:!temperature;
        incr step
      in
      for _ = 1 to !thermalization do
        run_sweep ()
      done;
      let energies = ref [] in
      let magnetizations = ref [] in
      let absolute_magnetizations = ref [] in
      let size = float_of_int (Ising.Model.size state.Ising.model) in
      for measured = 1 to !sweeps do
        run_sweep ();
        if measured mod !sample_interval = 0 then (
          let energy_per_spin = state.Ising.energy /. size in
          let magnetization_per_spin =
            float_of_int state.Ising.magnetization /. size
          in
          energies := energy_per_spin :: !energies;
          magnetizations := magnetization_per_spin :: !magnetizations;
          absolute_magnetizations :=
            abs_float magnetization_per_spin :: !absolute_magnetizations;
          match output_channel with
          | None -> ()
          | Some channel ->
              Printf.fprintf channel "%d,%.17g,%d,%.17g,%.17g\n" !step
                state.Ising.energy state.Ising.magnetization energy_per_spin
                magnetization_per_spin)
      done;
      let energy_stats = Ising.Stats.summarize (Array.of_list (List.rev !energies)) in
      let magnetization_stats =
        Ising.Stats.summarize (Array.of_list (List.rev !magnetizations))
      in
      let absolute_magnetization_stats =
        Ising.Stats.summarize (Array.of_list (List.rev !absolute_magnetizations))
      in
      Printf.printf "algorithm=%s\n" (String.lowercase_ascii !algorithm);
      print_model state.Ising.model;
      Printf.printf "temperature=%.17g\n" !temperature;
      Printf.printf "starting_step=%d\nfinal_step=%d\nsamples=%d\n" starting_step !step
        energy_stats.samples;
      Printf.printf
        "energy_per_spin=%.17g\nenergy_per_spin_stderr=%.17g\nenergy_autocorrelation=%.17g\n"
        energy_stats.mean energy_stats.standard_error
        energy_stats.integrated_autocorrelation;
      Printf.printf
        "magnetization_per_spin=%.17g\nmagnetization_per_spin_stderr=%.17g\n"
        magnetization_stats.mean magnetization_stats.standard_error;
      Printf.printf
        "abs_magnetization_per_spin=%.17g\nabs_magnetization_per_spin_stderr=%.17g\nabs_magnetization_autocorrelation=%.17g\n"
        absolute_magnetization_stats.mean absolute_magnetization_stats.standard_error
        absolute_magnetization_stats.integrated_autocorrelation;
      Printf.printf "acceptance=%.17g\n" (Ising.State.acceptance state));
  if !checkpoint <> "" then
    Ising.Checkpoint.save !checkpoint state
      ~step:(starting_step + !thermalization + !sweeps)
