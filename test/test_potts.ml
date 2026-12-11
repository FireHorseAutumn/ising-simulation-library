let check condition message = if not condition then failwith message

let close ?(tolerance = 1e-10) expected actual message =
  if abs_float (expected -. actual) > tolerance then
    failwith
      (Printf.sprintf "%s: expected %.17g, got %.17g" message expected actual)

let expect_invalid label operation =
  match operation () with
  | _ -> failwith (label ^ ": expected Invalid_argument")
  | exception Invalid_argument _ -> ()

let int_pow base exponent =
  let rec loop value remaining =
    if remaining = 0 then value else loop (value * base) (remaining - 1)
  in
  loop 1 exponent

let spins_equal left right = Array.for_all2 ( = ) left.Potts.spins right.Potts.spins

let fields =
  [|
    [| 0.1; -0.05; 0.2 |];
    [| -0.2; 0.0; 0.1 |];
    [| 0.05; 0.15; -0.1 |];
    [| 0.0; -0.2; 0.05 |];
  |]

let weighted_model () =
  Potts.Model.of_bonds ~q:3 ~size:4 ~fields
    [| (0, 1, 0.5); (0, 1, 0.3); (1, 2, -0.7); (2, 3, 0.9); (3, 0, 0.4) |]

let ferromagnetic_model () =
  Potts.Model.of_bonds ~q:3 ~size:4 ~fields:(Potts.Model.zero_fields 3 4)
    [| (0, 1, 0.5); (0, 1, 0.3); (1, 2, 0.7); (2, 3, 0.9); (3, 0, 0.4) |]

let check_consistent state label =
  let exact_energy = Potts.State.energy_of_spins state.Potts.model state.Potts.spins in
  close ~tolerance:1e-9 exact_energy state.Potts.energy (label ^ " energy drift");
  let exact_counts = Potts.State.counts_of_spins state.Potts.model.q state.Potts.spins in
  check (exact_counts = state.Potts.counts) (label ^ " count drift");
  let fractions = Potts.State.state_fractions state in
  close 1.0 (Array.fold_left ( +. ) 0.0 fractions) (label ^ " fraction normalization")

let test_cold_state () =
  let model = Potts.Model.create ~q:3 ~width:3 ~height:3 ~j:1.0 ~field:0.25 in
  let state = Potts.State.create model ~seed:1 ~initial:(`Cold 0) () in
  close (-18.0 -. (9.0 *. 0.25)) state.Potts.energy "cold-state energy";
  check (state.Potts.counts = [| 9; 0; 0 |]) "cold-state counts";
  close 1.0 (Potts.State.magnetization state) "cold-state magnetization";
  check (Potts.Model.bond_count model = 18) "periodic bond count";
  let arbitrary = weighted_model () in
  let arbitrary_state = Potts.State.create arbitrary ~seed:1 ~initial:(`Cold 0) () in
  close (-1.35) arbitrary_state.Potts.energy "weighted cold-state energy";
  check (arbitrary_state.Potts.counts = [| 4; 0; 0 |]) "weighted cold-state counts"

let test_update_deltas () =
  let model = weighted_model () in
  let n = Potts.Model.size model in
  for configuration = 0 to int_pow model.Potts.q n - 1 do
    let spins =
      Array.init n (fun index ->
          (configuration / int_pow model.Potts.q index) mod model.Potts.q)
    in
    let state = Potts.State.create model ~seed:7 ~initial:(`Spins spins) () in
    for index = 0 to n - 1 do
      for candidate = 0 to model.Potts.q - 1 do
        let updated = Potts.State.copy state in
        let delta = Potts.State.delta_energy updated index candidate in
        let before = updated.Potts.energy in
        Potts.State.set_with_delta updated index candidate delta;
        let exact_after = Potts.State.energy_of_spins model updated.Potts.spins in
        close (before +. delta) exact_after "update delta";
        check_consistent updated "single-site update"
      done
    done
  done

let test_validation () =
  expect_invalid "q" (fun () ->
      Potts.Model.create ~q:1 ~width:2 ~height:2 ~j:1.0 ~field:0.0);
  expect_invalid "field state count" (fun () ->
      Potts.Model.of_bonds ~q:3 ~size:2 ~fields:[| [| 0.0 |]; [| 0.0 |] |]
        [| (0, 1, 1.0) |]);
  expect_invalid "field count" (fun () ->
      Potts.Model.of_bonds ~q:3 ~size:2 ~fields:[| [| 0.0; 0.0; 0.0 |] |]
        [| (0, 1, 1.0) |]);
  let model = weighted_model () in
  expect_invalid "initial spin" (fun () ->
      Potts.State.create model ~seed:1 ~initial:(`Cold 3) ());
  let state = Potts.State.create model ~seed:1 () in
  expect_invalid "candidate spin" (fun () -> Potts.State.delta_energy state 0 3);
  expect_invalid "site" (fun () -> Potts.State.delta_energy state 4 0);
  expect_invalid "Swendsen-Wang field" (fun () ->
      Potts.Swendsen_wang.step state ~temperature:1.0);
  let antiferro = Potts.Model.create ~q:3 ~width:2 ~height:2 ~j:(-1.0) ~field:0.0 in
  let antiferro_state = Potts.State.create antiferro ~seed:1 () in
  expect_invalid "Swendsen-Wang antiferromagnet" (fun () ->
      Potts.Swendsen_wang.step antiferro_state ~temperature:1.0);
  let independent =
    Potts.Model.of_bonds ~q:3 ~size:3 ~fields:(Potts.Model.zero_fields 3 3) [||]
  in
  let independent_state = Potts.State.create independent ~seed:11 () in
  check (Potts.Model.swendsen_wang_compatible independent) "empty graph rejected";
  for _ = 1 to 10 do
    Potts.Swendsen_wang.step independent_state ~temperature:1.0
  done;
  close 0.0 independent_state.Potts.energy "independent-spin energy"

let test_determinism () =
  let updates =
    [ ("Metropolis", Potts.Metropolis.sweep); ("heat bath", Potts.Heat_bath.sweep) ]
  in
  List.iter
    (fun (label, update) ->
      let left = Potts.State.create (weighted_model ()) ~seed:99 () in
      let right = Potts.State.create (weighted_model ()) ~seed:99 () in
      check (spins_equal left right) (label ^ " seeded initial states differ");
      for _ = 1 to 100 do
        update left ~temperature:1.7;
        update right ~temperature:1.7;
        check (spins_equal left right) (label ^ " seeded trajectories diverged");
        close left.Potts.energy right.Potts.energy (label ^ " deterministic energy")
      done;
      check_consistent left label)
    updates

let test_swendsen_wang () =
  let models =
    List.map
      (fun (q, width, height) -> Potts.Model.create ~q ~width ~height ~j:1.0 ~field:0.0)
      [ (3, 4, 4); (3, 3, 2); (3, 2, 2); (4, 2, 3) ]
    @ [ ferromagnetic_model () ]
  in
  List.iter
    (fun model ->
      let state = Potts.State.create model ~seed:31415 () in
      for _ = 1 to 200 do
        Potts.Swendsen_wang.step state ~temperature:1.1;
        check_consistent state "Swendsen-Wang"
      done)
    models

let test_checkpoint () =
  let cases =
    [
      (weighted_model (), Potts.Metropolis.sweep);
      (weighted_model (), Potts.Heat_bath.sweep);
      (ferromagnetic_model (), Potts.Swendsen_wang.step);
    ]
  in
  List.iter
    (fun (model, update) ->
      let original = Potts.State.create model ~seed:2718 () in
      for _ = 1 to 20 do
        update original ~temperature:1.4
      done;
      let path = Filename.temp_file "potts-checkpoint-" ".bin" in
      Fun.protect
        ~finally:(fun () -> if Sys.file_exists path then Sys.remove path)
        (fun () ->
          Potts.Checkpoint.save path original ~step:123;
          let restored, step = Potts.Checkpoint.load path in
          check (step = 123) "checkpoint step";
          check (spins_equal original restored) "checkpoint spins";
          check (original.Potts.model.q = restored.Potts.model.q) "checkpoint q";
          check
            (original.Potts.model.graph.edges = restored.Potts.model.graph.edges)
            "checkpoint graph";
          check
            (original.Potts.model.couplings = restored.Potts.model.couplings)
            "checkpoint couplings";
          check (original.Potts.model.fields = restored.Potts.model.fields) "checkpoint fields";
          check (original.Potts.counts = restored.Potts.counts) "checkpoint counts";
          close original.Potts.energy restored.Potts.energy "checkpoint energy";
          for _ = 1 to 20 do
            update original ~temperature:1.4;
            update restored ~temperature:1.4;
            check (spins_equal original restored) "checkpoint RNG continuation"
          done))
    cases

let () =
  test_cold_state ();
  test_update_deltas ();
  test_validation ();
  test_determinism ();
  test_swendsen_wang ();
  test_checkpoint ();
  print_endline "OCaml Potts engine checks passed"
