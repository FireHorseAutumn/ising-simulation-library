type reference = {
  case_id : string;
  q : int;
  size : int;
  bond_count : int;
  temperature : float;
  partition_function : float;
  mean_energy : float;
  mean_energy_squared : float;
  mean_magnetization : float;
  mean_magnetization_squared : float;
  mean_state_fractions : float array;
}

let fail message = raise (Failure message)

let close label expected actual =
  let tolerance = 1e-10 *. max 1.0 (abs_float expected) in
  if abs_float (expected -. actual) > tolerance then
    fail (Printf.sprintf "%s: exact %.17g, OCaml %.17g" label expected actual)

let parse_reference line =
  match Array.of_list (String.split_on_char ',' line) with
  | fields when Array.length fields = 11 ->
      {
        case_id = fields.(0);
        q = int_of_string fields.(1);
        size = int_of_string fields.(2);
        bond_count = int_of_string fields.(3);
        temperature = float_of_string fields.(4);
        partition_function = float_of_string fields.(5);
        mean_energy = float_of_string fields.(6);
        mean_energy_squared = float_of_string fields.(7);
        mean_magnetization = float_of_string fields.(8);
        mean_magnetization_squared = float_of_string fields.(9);
        mean_state_fractions =
          Array.map float_of_string (Array.of_list (String.split_on_char ';' fields.(10)));
      }
  | _ -> fail ("invalid Potts oracle row: " ^ line)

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
    23 name

let int_pow base exponent =
  let rec loop value remaining =
    if remaining = 0 then value else loop (value * base) (remaining - 1)
  in
  loop 1 exponent

let check_exact model reference =
  let n = Potts.Model.size model in
  let q = model.Potts.q in
  let powers = Array.init (n + 1) (int_pow q) in
  let configurations =
    Array.init powers.(n) (fun configuration ->
        Array.init n (fun index -> (configuration / powers.(index)) mod q))
  in
  let energies = Array.map (Potts.State.energy_of_spins model) configurations in
  let minimum_energy = Array.fold_left min energies.(0) energies in
  let weights =
    Array.map
      (fun energy -> exp (-.(energy -. minimum_energy) /. reference.temperature))
      energies
  in
  let scaled_partition = Array.fold_left ( +. ) 0.0 weights in
  let partition_function = exp (-.minimum_energy /. reference.temperature) *. scaled_partition in
  let normalize total = total /. scaled_partition in
  let energy_sum = ref 0.0 in
  let energy_squared_sum = ref 0.0 in
  let magnetization_sum = ref 0.0 in
  let magnetization_squared_sum = ref 0.0 in
  let fraction_sums = Array.make q 0.0 in
  Array.iteri
    (fun index spins ->
      let energy = energies.(index) in
      let weight = weights.(index) in
      let magnetization = Potts.State.magnetization_of_spins q spins in
      energy_sum := !energy_sum +. (weight *. energy);
      energy_squared_sum := !energy_squared_sum +. (weight *. energy *. energy);
      magnetization_sum := !magnetization_sum +. (weight *. magnetization);
      magnetization_squared_sum :=
        !magnetization_squared_sum +. (weight *. magnetization *. magnetization);
      Array.iter
        (fun spin -> fraction_sums.(spin) <- fraction_sums.(spin) +. (weight /. float_of_int n))
        spins)
    configurations;
  let label name = reference.case_id ^ " " ^ name in
  close (label "partition function") reference.partition_function partition_function;
  close (label "mean energy") reference.mean_energy (normalize !energy_sum);
  close (label "mean energy squared") reference.mean_energy_squared
    (normalize !energy_squared_sum);
  close (label "mean magnetization") reference.mean_magnetization
    (normalize !magnetization_sum);
  close (label "mean magnetization squared") reference.mean_magnetization_squared
    (normalize !magnetization_squared_sum);
  Array.iteri
    (fun state expected ->
      close (label (Printf.sprintf "state %d fraction" state)) expected
        (normalize fraction_sums.(state)))
    reference.mean_state_fractions

let check_sampling algorithm model reference =
  let state = Potts.State.create model ~seed:(seed_for reference.case_id) () in
  let update, algorithm_name =
    match algorithm with
    | `Metropolis -> (Potts.Metropolis.sweep, "Metropolis")
    | `Heat_bath -> (Potts.Heat_bath.sweep, "heat bath")
    | `Swendsen_wang -> (Potts.Swendsen_wang.step, "Swendsen-Wang")
  in
  for _ = 1 to 2000 do
    update state ~temperature:reference.temperature
  done;
  let size = float_of_int (Potts.Model.size model) in
  let sample_count = 10000 in
  let energies = Array.make sample_count 0.0 in
  let magnetizations = Array.make sample_count 0.0 in
  let fractions = Array.init model.Potts.q (fun _ -> Array.make sample_count 0.0) in
  for sample = 0 to sample_count - 1 do
    update state ~temperature:reference.temperature;
    energies.(sample) <- Potts.State.energy_of_spins model state.Potts.spins /. size;
    magnetizations.(sample) <- Potts.State.magnetization state;
    let values = Potts.State.state_fractions state in
    Array.iteri (fun state_index value -> fractions.(state_index).(sample) <- value) values
  done;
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
  compare "energy" (reference.mean_energy /. size) (Ising.Stats.summarize energies);
  compare "magnetization" reference.mean_magnetization
    (Ising.Stats.summarize magnetizations);
  Array.iteri
    (fun state_index expected ->
      compare
        (Printf.sprintf "state %d fraction" state_index)
        expected
        (Ising.Stats.summarize fractions.(state_index)))
    reference.mean_state_fractions

let () =
  if Array.length Sys.argv < 3 then
    fail "usage: potts_oracle_compare POTTS_EXACT.csv MODEL...";
  let references = read_references Sys.argv.(1) in
  for argument = 2 to Array.length Sys.argv - 1 do
    let path = Sys.argv.(argument) in
    let name = case_name path in
    let reference =
      match List.find_opt (fun candidate -> candidate.case_id = name) references with
      | Some reference -> reference
      | None -> fail ("missing Potts oracle row for " ^ name)
    in
    let model, temperature = Potts.Model_file.load path in
    if model.Potts.q <> reference.q then fail ("q mismatch for " ^ name);
    if Potts.Model.size model <> reference.size then fail ("size mismatch for " ^ name);
    if Potts.Model.bond_count model <> reference.bond_count then
      fail ("bond-count mismatch for " ^ name);
    if Array.length reference.mean_state_fractions <> reference.q then
      fail ("state-fraction count mismatch for " ^ name);
    close (name ^ " temperature") reference.temperature temperature;
    check_exact model reference;
    check_sampling `Metropolis model reference;
    check_sampling `Heat_bath model reference;
    if Potts.Model.swendsen_wang_compatible model then
      check_sampling `Swendsen_wang model reference;
    Printf.printf "Potts oracle comparison passed: %s (q=%d, N=%d, E=%d, T=%g)\n%!" name
      reference.q reference.size reference.bond_count reference.temperature
  done
