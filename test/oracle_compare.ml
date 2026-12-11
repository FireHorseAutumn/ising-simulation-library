type reference = {
  case_id : string;
  size : int;
  bond_count : int;
  temperature : float;
  partition_function : float;
  mean_energy : float;
  mean_energy_squared : float;
  mean_magnetization : float;
  mean_magnetization_squared : float;
  mean_absolute_magnetization : float;
}

let fail message = raise (Failure message)

let close label expected actual =
  let tolerance = 1e-10 *. max 1.0 (abs_float expected) in
  if abs_float (expected -. actual) > tolerance then
    fail (Printf.sprintf "%s: exact %.17g, OCaml %.17g" label expected actual)

let parse_reference line =
  match Array.of_list (String.split_on_char ',' line) with
  | fields when Array.length fields = 10 ->
      {
        case_id = fields.(0);
        size = int_of_string fields.(1);
        bond_count = int_of_string fields.(2);
        temperature = float_of_string fields.(3);
        partition_function = float_of_string fields.(4);
        mean_energy = float_of_string fields.(5);
        mean_energy_squared = float_of_string fields.(6);
        mean_magnetization = float_of_string fields.(7);
        mean_magnetization_squared = float_of_string fields.(8);
        mean_absolute_magnetization = float_of_string fields.(9);
      }
  | _ -> fail ("invalid oracle row: " ^ line)

let read_references path =
  let channel = open_in path in
  Fun.protect
    ~finally:(fun () -> close_in_noerr channel)
    (fun () ->
      ignore (input_line channel);
      let rec read rows =
        match input_line channel with
        | line -> read (parse_reference line :: rows)
        | exception End_of_file -> List.rev rows
      in
      read [])

let case_name path =
  let base = Filename.basename path in
  try Filename.chop_extension base with
  | Invalid_argument _ -> base

let seed_for name =
  String.fold_left
    (fun seed character -> ((seed * 31) + Char.code character) land 0x3fffffff)
    17 name

let check_exact model reference =
  let n = Ising.Model.size model in
  let partition_function = ref 0.0 in
  let energy_sum = ref 0.0 in
  let energy_squared_sum = ref 0.0 in
  let magnetization_sum = ref 0.0 in
  let magnetization_squared_sum = ref 0.0 in
  let absolute_magnetization_sum = ref 0.0 in
  for configuration = 0 to (1 lsl n) - 1 do
    let spins =
      Array.init n (fun index ->
          if configuration land (1 lsl index) = 0 then -1 else 1)
    in
    let state = Ising.State.create model ~seed:0 ~initial:(`Spins spins) () in
    let energy = state.Ising.energy in
    let magnetization = float_of_int state.Ising.magnetization in
    let weight = exp (-.energy /. reference.temperature) in
    partition_function := !partition_function +. weight;
    energy_sum := !energy_sum +. (weight *. energy);
    energy_squared_sum := !energy_squared_sum +. (weight *. energy *. energy);
    magnetization_sum := !magnetization_sum +. (weight *. magnetization);
    magnetization_squared_sum :=
      !magnetization_squared_sum +. (weight *. magnetization *. magnetization);
    absolute_magnetization_sum :=
      !absolute_magnetization_sum +. (weight *. abs_float magnetization)
  done;
  let normalize total = total /. !partition_function in
  let label name = reference.case_id ^ " " ^ name in
  close (label "partition function") reference.partition_function !partition_function;
  close (label "mean energy") reference.mean_energy (normalize !energy_sum);
  close (label "mean energy squared") reference.mean_energy_squared
    (normalize !energy_squared_sum);
  close (label "mean magnetization") reference.mean_magnetization
    (normalize !magnetization_sum);
  close (label "mean magnetization squared") reference.mean_magnetization_squared
    (normalize !magnetization_squared_sum);
  close (label "mean absolute magnetization") reference.mean_absolute_magnetization
    (normalize !absolute_magnetization_sum)

let check_sampling algorithm model reference =
  let state = Ising.State.create model ~seed:(seed_for reference.case_id) () in
  let sweep =
    match algorithm with
    | `Metropolis -> Ising.Metropolis.sweep
    | `Wolff -> Ising.Wolff.step
  in
  for _ = 1 to 2000 do
    sweep state ~temperature:reference.temperature
  done;
  let size = float_of_int (Ising.Model.size model) in
  let sample_count = 10000 in
  let energies = Array.make sample_count 0.0 in
  let absolute_magnetizations = Array.make sample_count 0.0 in
  for sample = 0 to sample_count - 1 do
    sweep state ~temperature:reference.temperature;
    energies.(sample) <- Ising.State.energy_of_spins model state.Ising.spins /. size;
    absolute_magnetizations.(sample) <-
      abs_float (float_of_int state.Ising.magnetization) /. size
  done;
  let energy_stats = Ising.Stats.summarize energies in
  let magnetization_stats = Ising.Stats.summarize absolute_magnetizations in
  let algorithm_name =
    match algorithm with
    | `Metropolis -> "Metropolis"
    | `Wolff -> "Wolff"
  in
  let compare label exact summary =
    let tolerance = max 0.03 (8.0 *. summary.Ising.Stats.standard_error) in
    let difference = abs_float (exact -. summary.Ising.Stats.mean) in
    if difference > tolerance then
      fail
        (Printf.sprintf
           "%s %s %s: exact %.17g, sampled %.17g, stderr %.17g, difference %.17g"
           algorithm_name reference.case_id label exact summary.Ising.Stats.mean
           summary.Ising.Stats.standard_error difference)
  in
  compare "energy" (reference.mean_energy /. size) energy_stats;
  compare "absolute magnetization" (reference.mean_absolute_magnetization /. size)
    magnetization_stats

let () =
  if Array.length Sys.argv < 3 then
    fail "usage: oracle_compare EXACT.csv MODEL...";
  let references = read_references Sys.argv.(1) in
  for argument = 2 to Array.length Sys.argv - 1 do
    let path = Sys.argv.(argument) in
    let name = case_name path in
    let reference =
      match List.find_opt (fun candidate -> candidate.case_id = name) references with
      | Some reference -> reference
      | None -> fail ("missing oracle row for " ^ name)
    in
    let model, temperature = Ising.Model_file.load path in
    if Ising.Model.size model <> reference.size then fail ("size mismatch for " ^ name);
    if Ising.Model.bond_count model <> reference.bond_count then
      fail ("bond-count mismatch for " ^ name);
    close (name ^ " temperature") reference.temperature temperature;
    check_exact model reference;
    check_sampling `Metropolis model reference;
    if Ising.Model.wolff_compatible model then check_sampling `Wolff model reference;
    Printf.printf "oracle comparison passed: %s (N=%d, E=%d, T=%g)\n%!" name
      reference.size reference.bond_count reference.temperature
  done
