let width = ref 4
let height = ref 4
let q = ref 3
let j = ref 1.0
let field = ref 0.0
let temperature = ref 1.0
let temperature_explicit = ref false
let seed = ref 42
let thermalization = ref 1000
let sweeps = ref 5000
let sample_interval = ref 1
let algorithm = ref "heat-bath"
let initial = ref "hot"
let graph_file = ref ""
let output = ref ""
let checkpoint = ref ""
let resume = ref ""

let options =
  [
    ("--width", Arg.Set_int width, "Square-lattice width (default: 4)");
    ("--height", Arg.Set_int height, "Square-lattice height (default: 4)");
    ("--q", Arg.Set_int q, "Number of Potts states (default: 3)");
    ("--j", Arg.Set_float j, "Uniform square-lattice coupling (default: 1.0)");
    ("--field", Arg.Set_float field, "Uniform field favoring state 0 (default: 0.0)");
    ( "--temperature",
      Arg.Float (fun value ->
          temperature := value;
          temperature_explicit := true),
      "Temperature in k_B units; overrides a model-file value" );
    ("--seed", Arg.Set_int seed, "Random seed for a new run (default: 42)");
    ("--thermalization", Arg.Set_int thermalization, "Unsampled update steps (default: 1000)");
    ("--sweeps", Arg.Set_int sweeps, "Measured local sweeps or Swendsen-Wang steps (default: 5000)");
    ("--sample-interval", Arg.Set_int sample_interval, "Update steps between samples");
    ("--algorithm", Arg.Set_string algorithm, "metropolis, heat-bath, or swendsen-wang");
    ("--initial", Arg.Set_string initial, "hot or a state label such as 0 (default: hot)");
    ("--graph", Arg.Set_string graph_file, "Load a square or arbitrary Potts model file");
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
  (match model.Potts.kind with
  | Ising.Square (width, height) ->
      Printf.printf "shape=square\nwidth=%d\nheight=%d\n" width height
  | Ising.Arbitrary -> print_endline "shape=arbitrary");
  let coupling =
    match uniform model.Potts.couplings with
    | Some value -> Printf.sprintf "%.17g" value
    | None -> "nonuniform"
  in
  let fields =
    if
      Array.for_all
        (fun site_fields -> Array.for_all (fun value -> value = 0.0) site_fields)
        model.Potts.fields
    then "zero"
    else "nonzero"
  in
  Printf.printf "model=potts\nq=%d\nsize=%d\nbonds=%d\nj=%s\nfields=%s\n"
    model.Potts.q
    (Potts.Model.size model) (Potts.Model.bond_count model) coupling fields

let () =
  Arg.parse options
    (fun argument -> raise (Arg.Bad ("unexpected argument: " ^ argument)))
    "Usage: potts_cli [OPTIONS]";
  positive "--sweeps" !sweeps;
  positive "--sample-interval" !sample_interval;
  nonnegative "--thermalization" !thermalization;
  if not (Ising.Model.finite !temperature) || !temperature <= 0.0 then
    raise (Arg.Bad "--temperature must be positive and finite");
  let create_state model =
    let initial_state =
      match String.lowercase_ascii !initial with
      | "hot" -> `Hot
      | value ->
          (match int_of_string_opt value with
          | Some state when state >= 0 && state < model.Potts.q -> `Cold state
          | _ -> raise (Arg.Bad ("unknown initial state: " ^ value)))
    in
    (Potts.State.create model ~seed:!seed ~initial:initial_state (), 0)
  in
  let state, starting_step =
    match (!resume, !graph_file) with
    | "", "" ->
        let fields =
          Array.init (!width * !height) (fun _ ->
              Array.init !q (fun state -> if state = 0 then !field else 0.0))
        in
        create_state
          (Potts.Model.create_with_fields ~q:!q ~width:!width ~height:!height ~j:!j
             ~fields)
    | "", path ->
        let model, file_temperature = Potts.Model_file.load path in
        if not !temperature_explicit then temperature := file_temperature;
        create_state model
    | path, "" -> Potts.Checkpoint.load path
    | _, _ -> raise (Arg.Bad "--graph and --resume are mutually exclusive")
  in
  if not (Ising.Model.finite !temperature) || !temperature <= 0.0 then
    raise (Arg.Bad "--temperature must be positive and finite");
  let update =
    match String.lowercase_ascii !algorithm with
    | "metropolis" -> Potts.Metropolis.sweep
    | "heat-bath" | "heat_bath" | "heatbath" -> Potts.Heat_bath.sweep
    | "swendsen-wang" | "swendsen_wang" | "sw" -> Potts.Swendsen_wang.step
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
          output_string channel "step,energy,magnetization,energy_per_spin";
          for state_index = 0 to state.Potts.model.q - 1 do
            Printf.fprintf channel ",state_%d_fraction" state_index
          done;
          output_string channel "\n");
      let step = ref starting_step in
      let run_update () =
        update state ~temperature:!temperature;
        incr step
      in
      for _ = 1 to !thermalization do
        run_update ()
      done;
      let size = float_of_int (Potts.Model.size state.Potts.model) in
      let energies = ref [] in
      let magnetizations = ref [] in
      let fractions = Array.init state.Potts.model.q (fun _ -> ref []) in
      for measured = 1 to !sweeps do
        run_update ();
        if measured mod !sample_interval = 0 then (
          let energy_per_spin = state.Potts.energy /. size in
          let magnetization = Potts.State.magnetization state in
          let state_fractions = Potts.State.state_fractions state in
          energies := energy_per_spin :: !energies;
          magnetizations := magnetization :: !magnetizations;
          Array.iteri
            (fun state_index value -> fractions.(state_index) := value :: !(fractions.(state_index)))
            state_fractions;
          match output_channel with
          | None -> ()
          | Some channel ->
              Printf.fprintf channel "%d,%.17g,%.17g,%.17g" !step state.Potts.energy
                magnetization energy_per_spin;
              Array.iter (fun value -> Printf.fprintf channel ",%.17g" value) state_fractions;
              output_string channel "\n")
      done;
      let energy_stats = Ising.Stats.summarize (Array.of_list (List.rev !energies)) in
      let magnetization_stats =
        Ising.Stats.summarize (Array.of_list (List.rev !magnetizations))
      in
      Printf.printf "algorithm=%s\n" (String.lowercase_ascii !algorithm);
      print_model state.Potts.model;
      Printf.printf "temperature=%.17g\n" !temperature;
      Printf.printf "starting_step=%d\nfinal_step=%d\nsamples=%d\n" starting_step !step
        energy_stats.samples;
      Printf.printf
        "energy_per_spin=%.17g\nenergy_per_spin_stderr=%.17g\nenergy_autocorrelation=%.17g\n"
        energy_stats.mean energy_stats.standard_error
        energy_stats.integrated_autocorrelation;
      Printf.printf
        "magnetization=%.17g\nmagnetization_stderr=%.17g\nmagnetization_autocorrelation=%.17g\n"
        magnetization_stats.mean magnetization_stats.standard_error
        magnetization_stats.integrated_autocorrelation;
      Array.iteri
        (fun state_index samples ->
          let stats = Ising.Stats.summarize (Array.of_list (List.rev !samples)) in
          Printf.printf "state_%d_fraction=%.17g\nstate_%d_fraction_stderr=%.17g\n"
            state_index stats.mean state_index stats.standard_error)
        fractions;
      Printf.printf "acceptance=%.17g\n" (Potts.State.acceptance state));
  if !checkpoint <> "" then
    Potts.Checkpoint.save !checkpoint state
      ~step:(starting_step + !thermalization + !sweeps)
