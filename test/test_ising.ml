let check condition message = if not condition then failwith message

let close ?(tolerance = 1e-10) expected actual message =
  if abs_float (expected -. actual) > tolerance then
    failwith
      (Printf.sprintf "%s: expected %.17g, got %.17g" message expected actual)

let expect_invalid label operation =
  match operation () with
  | _ -> failwith (label ^ ": expected Invalid_argument")
  | exception Invalid_argument _ -> ()

let spins_equal left right = Array.for_all2 ( = ) left.Ising.spins right.Ising.spins

let weighted_model () =
  Ising.Model.of_bonds ~size:4 ~fields:[| 0.1; -0.2; 0.05; 0.0 |]
    [| (0, 1, 0.5); (0, 1, 0.3); (1, 2, -0.7); (2, 3, 0.9); (3, 0, 0.4) |]

let ferromagnetic_model () =
  Ising.Model.of_bonds ~size:4 ~fields:(Array.make 4 0.0)
    [| (0, 1, 0.5); (0, 1, 0.3); (1, 2, 0.7); (2, 3, 0.9); (3, 0, 0.4) |]

let test_cold_state () =
  let model = Ising.Model.create ~width:3 ~height:3 ~j:1.0 ~field:0.25 in
  let state = Ising.State.create model ~seed:1 ~initial:(`Cold 1) () in
  close (-18.0 -. (9.0 *. 0.25)) state.Ising.energy "cold-state energy";
  check (state.Ising.magnetization = 9) "cold-state magnetization";
  check (Ising.Model.bond_count model = 18) "periodic bond count";
  let arbitrary = weighted_model () in
  let arbitrary_state = Ising.State.create arbitrary ~seed:1 ~initial:(`Cold 1) () in
  close (-1.35) arbitrary_state.Ising.energy "weighted cold-state energy";
  check (arbitrary_state.Ising.magnetization = 4) "weighted cold-state magnetization"

let test_flip_deltas () =
  let models =
    [ Ising.Model.create ~width:2 ~height:3 ~j:(-0.8) ~field:0.2; weighted_model () ]
  in
  List.iter
    (fun model ->
      let n = Ising.Model.size model in
      for configuration = 0 to (1 lsl n) - 1 do
        let spins =
          Array.init n (fun index ->
              if configuration land (1 lsl index) = 0 then -1 else 1)
        in
        let state = Ising.State.create model ~seed:7 ~initial:(`Spins spins) () in
        for index = 0 to n - 1 do
          let candidate = Ising.State.copy state in
          let delta = Ising.State.delta_energy candidate index in
          let before = candidate.Ising.energy in
          Ising.State.flip_with_delta candidate index delta;
          let exact_after = Ising.State.energy_of_spins model candidate.Ising.spins in
          close (before +. delta) exact_after "flip delta";
          close exact_after candidate.Ising.energy "incremental energy";
          check
            (candidate.Ising.magnetization
            = Ising.State.magnetization_of_spins candidate.Ising.spins)
            "incremental magnetization"
        done
      done)
    models

let test_graph_validation () =
  let model = ferromagnetic_model () in
  check (Array.length model.Ising.graph.adjacency.(0) = 3) "parallel-edge adjacency";
  expect_invalid "self edge" (fun () ->
      Ising.Graph.create ~size:2 ~edges:[| (0, 0) |]);
  expect_invalid "edge endpoint" (fun () ->
      Ising.Graph.create ~size:2 ~edges:[| (0, 2) |]);
  expect_invalid "field count" (fun () ->
      Ising.Model.of_bonds ~size:2 ~fields:[| 0.0 |] [| (0, 1, 1.0) |]);
  let graph = Ising.Graph.create ~size:2 ~edges:[| (0, 1) |] in
  expect_invalid "coupling count" (fun () ->
      Ising.Model.of_graph ~couplings:[||] ~fields:[| 0.0; 0.0 |] graph);
  let independent = Ising.Model.of_bonds ~size:3 ~fields:(Array.make 3 0.0) [||] in
  let state = Ising.State.create independent ~seed:11 () in
  check (Ising.Model.wolff_compatible independent) "empty graph rejected by Wolff";
  for _ = 1 to 10 do
    Ising.Wolff.step state ~temperature:1.0
  done;
  close 0.0 state.Ising.energy "independent-spin energy"

let test_metropolis_determinism () =
  let model = weighted_model () in
  let left = Ising.State.create model ~seed:99 () in
  let right = Ising.State.create model ~seed:99 () in
  check (spins_equal left right) "seeded initial states differ";
  for _ = 1 to 100 do
    Ising.Metropolis.sweep left ~temperature:1.7;
    Ising.Metropolis.sweep right ~temperature:1.7;
    check (spins_equal left right) "seeded trajectories diverged";
    close left.Ising.energy right.Ising.energy "deterministic energy"
  done;
  let recomputed = Ising.State.energy_of_spins model left.Ising.spins in
  close ~tolerance:1e-9 recomputed left.Ising.energy "Metropolis energy drift";
  check
    (left.Ising.magnetization = Ising.State.magnetization_of_spins left.Ising.spins)
    "Metropolis magnetization drift"

let test_wolff () =
  let models =
    List.map (fun (width, height) ->
        Ising.Model.create ~width ~height ~j:1.0 ~field:0.0)
      [ (4, 4); (3, 2); (2, 2); (2, 3) ]
    @ [ ferromagnetic_model () ]
  in
  List.iter
    (fun model ->
      let state = Ising.State.create model ~seed:31415 () in
      for _ = 1 to 200 do
        Ising.Wolff.step state ~temperature:2.269;
        let exact_energy = Ising.State.energy_of_spins model state.Ising.spins in
        close ~tolerance:1e-9 exact_energy state.Ising.energy "Wolff energy drift";
        check
          (state.Ising.magnetization
          = Ising.State.magnetization_of_spins state.Ising.spins)
          "Wolff magnetization drift"
      done)
    models;
  let field_model = Ising.Model.create ~width:2 ~height:2 ~j:1.0 ~field:0.1 in
  let field_state = Ising.State.create field_model ~seed:1 () in
  expect_invalid "Wolff field" (fun () -> Ising.Wolff.step field_state ~temperature:1.0);
  let antiferro_model = Ising.Model.create ~width:2 ~height:2 ~j:(-1.0) ~field:0.0 in
  let antiferro_state = Ising.State.create antiferro_model ~seed:1 () in
  expect_invalid "Wolff antiferromagnet" (fun () ->
      Ising.Wolff.step antiferro_state ~temperature:1.0);
  let weighted_state = Ising.State.create (weighted_model ()) ~seed:1 () in
  expect_invalid "Wolff weighted antiferromagnet" (fun () ->
      Ising.Wolff.step weighted_state ~temperature:1.0)

let test_checkpoint () =
  let cases =
    [ (weighted_model (), Ising.Metropolis.sweep); (ferromagnetic_model (), Ising.Wolff.step) ]
  in
  List.iter
    (fun (model, update) ->
      let original = Ising.State.create model ~seed:2718 () in
      for _ = 1 to 20 do
        update original ~temperature:2.0
      done;
      let path = Filename.temp_file "ising-checkpoint-" ".bin" in
      Fun.protect
        ~finally:(fun () -> if Sys.file_exists path then Sys.remove path)
        (fun () ->
          Ising.Checkpoint.save path original ~step:123;
          let restored, step = Ising.Checkpoint.load path in
          check (step = 123) "checkpoint step";
          check (spins_equal original restored) "checkpoint spins";
          check
            (original.Ising.model.graph.edges = restored.Ising.model.graph.edges)
            "checkpoint graph";
          check
            (original.Ising.model.couplings = restored.Ising.model.couplings)
            "checkpoint couplings";
          check (original.Ising.model.fields = restored.Ising.model.fields) "checkpoint fields";
          close original.Ising.energy restored.Ising.energy "checkpoint energy";
          check
            (original.Ising.magnetization = restored.Ising.magnetization)
            "checkpoint magnetization";
          for _ = 1 to 20 do
            update original ~temperature:2.0;
            update restored ~temperature:2.0;
            check (spins_equal original restored) "checkpoint RNG continuation"
          done))
    cases

let test_stats () =
  let constant = Ising.Stats.summarize (Array.make 100 2.5) in
  close 2.5 constant.Ising.Stats.mean "constant-series mean";
  close 0.0 constant.Ising.Stats.standard_error "constant-series error";
  close 1.0 constant.Ising.Stats.integrated_autocorrelation "constant-series tau";
  let values = Array.init 1000 (fun index -> if index mod 2 = 0 then 1.0 else -1.0) in
  let summary = Ising.Stats.summarize values in
  close 0.0 summary.Ising.Stats.mean "alternating-series mean";
  check
    (summary.Ising.Stats.standard_error > 0.0)
    "nonconstant series has zero standard error";
  check
    (Ising.Model.finite summary.Ising.Stats.integrated_autocorrelation)
    "nonfinite integrated autocorrelation"

let () =
  test_cold_state ();
  test_flip_deltas ();
  test_graph_validation ();
  test_metropolis_determinism ();
  test_wolff ();
  test_checkpoint ();
  test_stats ();
  print_endline "OCaml engine checks passed"
