type model_kind = Square of int * int | Arbitrary

type graph = {
  size : int;
  edges : (int * int) array;
  adjacency : (int * int) array array;
}

type model = {
  graph : graph;
  couplings : float array;
  fields : float array;
  kind : model_kind;
}

type state = {
  model : model;
  spins : int array;
  mutable energy : float;
  mutable magnetization : int;
  rng : Random.State.t;
  mutable attempted : int;
  mutable accepted : int;
}

module Graph = struct
  type t = graph

  let create ~size ~edges =
    if size <= 0 then invalid_arg "Ising.Graph.create: size must be positive";
    let edges = Array.copy edges in
    Array.iter
      (fun (a, b) ->
        if a < 0 || a >= size || b < 0 || b >= size then
          invalid_arg "Ising.Graph.create: edge endpoint outside graph";
        if a = b then invalid_arg "Ising.Graph.create: self edges are unsupported")
      edges;
    let adjacency = Array.init size (fun _ -> []) in
    Array.iteri
      (fun edge_index (a, b) ->
        adjacency.(a) <- (b, edge_index) :: adjacency.(a);
        adjacency.(b) <- (a, edge_index) :: adjacency.(b))
      edges;
    let adjacency =
      Array.map (fun entries -> Array.of_list (List.rev entries)) adjacency
    in
    { size; edges; adjacency }
end

module Model = struct
  type t = model

  let finite x =
    match classify_float x with
    | FP_nan | FP_infinite -> false
    | FP_normal | FP_subnormal | FP_zero -> true

  let of_graph ?(kind = Arbitrary) ~couplings ~fields graph =
    if Array.length couplings <> Array.length graph.edges then
      invalid_arg "Ising.Model.of_graph: one coupling is required per edge";
    if Array.length fields <> graph.size then
      invalid_arg "Ising.Model.of_graph: one field is required per site";
    if not (Array.for_all finite couplings && Array.for_all finite fields) then
      invalid_arg "Ising.Model.of_graph: couplings and fields must be finite";
    (match kind with
    | Arbitrary -> ()
    | Square (width, height) ->
        if width < 2 || height < 2 || width * height <> graph.size then
          invalid_arg "Ising.Model.of_graph: inconsistent square metadata");
    {
      graph;
      couplings = Array.copy couplings;
      fields = Array.copy fields;
      kind;
    }

  let of_bonds ~size ~fields bonds =
    let edges = Array.map (fun (a, b, _) -> (a, b)) bonds in
    let couplings = Array.map (fun (_, _, coupling) -> coupling) bonds in
    of_graph ~couplings ~fields (Graph.create ~size ~edges)

  let create_with_fields ~width ~height ~j ~fields =
    if width < 2 || height < 2 then
      invalid_arg "Ising.Model.create: width and height must be at least 2";
    if not (finite j) then invalid_arg "Ising.Model.create: coupling must be finite";
    let n = width * height in
    let edges = Array.make (2 * n) (0, 0) in
    for y = 0 to height - 1 do
      for x = 0 to width - 1 do
        let i = x + (y * width) in
        let right = ((x + 1) mod width) + (y * width) in
        let down = x + (((y + 1) mod height) * width) in
        edges.(2 * i) <- (i, right);
        edges.((2 * i) + 1) <- (i, down)
      done
    done;
    let couplings = Array.make (2 * n) j in
    of_graph ~kind:(Square (width, height)) ~couplings ~fields
      (Graph.create ~size:n ~edges)

  let create ~width ~height ~j ~field =
    create_with_fields ~width ~height ~j ~fields:(Array.make (width * height) field)

  let size model = model.graph.size

  let bond_count model = Array.length model.graph.edges

  let index model ~x ~y =
    match model.kind with
    | Arbitrary -> invalid_arg "Ising.Model.index: model is not a square lattice"
    | Square (width, height) ->
        if x < 0 || x >= width || y < 0 || y >= height then
          invalid_arg "Ising.Model.index: coordinate outside lattice";
        x + (y * width)

  let wolff_compatible model =
    Array.for_all (fun field -> field = 0.0) model.fields
    && Array.for_all (fun coupling -> coupling >= 0.0) model.couplings
end

module Model_file = struct
  let error path line_number message =
    failwith (Printf.sprintf "%s:%d: %s" path line_number message)

  let parse_int path line_number value =
    try int_of_string value with
    | Failure _ -> error path line_number ("invalid integer: " ^ value)

  let parse_float path line_number value =
    try float_of_string value with
    | Failure _ -> error path line_number ("invalid float: " ^ value)

  let tokens line =
    let content =
      match String.index_opt line '#' with
      | None -> line
      | Some index -> String.sub line 0 index
    in
    String.split_on_char ' ' content
    |> List.filter (fun token -> String.length (String.trim token) > 0)

  let apply_fields path fields overrides =
    List.iter
      (fun (index, value) ->
        if index < 0 || index >= Array.length fields then
          failwith (Printf.sprintf "%s: field site outside graph: %d" path index);
        fields.(index) <- value)
      overrides

  let load path =
    let square = ref None in
    let sites = ref None in
    let coupling = ref 1.0 in
    let uniform_field = ref 0.0 in
    let temperature = ref None in
    let edges = ref [] in
    let overrides = ref [] in
    let channel = open_in path in
    let finish () =
      let fields size =
        let values = Array.make size !uniform_field in
        apply_fields path values (List.rev !overrides);
        values
      in
      let model =
        match (!square, !sites) with
        | Some _, Some _ -> failwith (path ^ ": use only one of square or sites")
        | Some (width, height), None ->
            if !edges <> [] then failwith (path ^ ": square models cannot declare edges");
            Model.create_with_fields ~width ~height ~j:!coupling
              ~fields:(fields (width * height))
        | None, Some size -> Model.of_bonds ~size ~fields:(fields size) (Array.of_list (List.rev !edges))
        | None, None -> failwith (path ^ ": missing square or sites directive")
      in
      let temperature_value =
        match !temperature with
        | None -> failwith (path ^ ": missing temperature directive")
        | Some value -> value
      in
      if not (Model.finite temperature_value) || temperature_value <= 0.0 then
        failwith (path ^ ": temperature must be positive and finite");
      (model, temperature_value)
    in
    Fun.protect
      ~finally:(fun () -> close_in_noerr channel)
      (fun () ->
        let rec read line_number =
          match input_line channel with
          | exception End_of_file -> finish ()
          | line ->
              (match tokens line with
              | [] -> ()
              | [ "square"; width; height ] ->
                  if !square <> None then error path line_number "duplicate square directive";
                  square := Some (parse_int path line_number width, parse_int path line_number height)
              | [ "sites"; size ] ->
                  if !sites <> None then error path line_number "duplicate sites directive";
                  sites := Some (parse_int path line_number size)
              | [ "coupling"; value ] -> coupling := parse_float path line_number value
              | [ "field"; value ] -> uniform_field := parse_float path line_number value
              | [ "field"; index; value ] ->
                  overrides :=
                    (parse_int path line_number index, parse_float path line_number value)
                    :: !overrides
              | [ "edge"; a; b; value ] ->
                  edges :=
                    ( parse_int path line_number a,
                      parse_int path line_number b,
                      parse_float path line_number value )
                    :: !edges
              | [ "temperature"; value ] -> temperature := Some (parse_float path line_number value)
              | _ -> error path line_number ("invalid directive: " ^ line));
              read (line_number + 1)
        in
        read 1)
end

module State = struct
  type t = state

  let energy_of_spins model spins =
    if Array.length spins <> Model.size model then
      invalid_arg "Ising.State.energy_of_spins: wrong spin count";
    Array.iter
      (fun spin ->
        if spin <> 1 && spin <> -1 then
          invalid_arg "Ising.State.energy_of_spins: spins must be +1 or -1")
      spins;
    let bond_energy = ref 0.0 in
    Array.iteri
      (fun edge_index (a, b) ->
        bond_energy :=
          !bond_energy
          -. (model.couplings.(edge_index) *. float_of_int (spins.(a) * spins.(b))))
      model.graph.edges;
    let field_energy = ref 0.0 in
    Array.iteri
      (fun index spin ->
        field_energy := !field_energy -. (model.fields.(index) *. float_of_int spin))
      spins;
    !bond_energy +. !field_energy

  let magnetization_of_spins spins = Array.fold_left ( + ) 0 spins

  let create ?(initial = `Hot) model ~seed () =
    let rng = Random.State.make [| seed |] in
    let spins =
      match initial with
      | `Hot -> Array.init (Model.size model) (fun _ ->
            if Random.State.bool rng then 1 else -1)
      | `Cold spin ->
          if spin <> 1 && spin <> -1 then
            invalid_arg "Ising.State.create: cold spin must be +1 or -1";
          Array.make (Model.size model) spin
      | `Spins values ->
          let copy = Array.copy values in
          ignore (energy_of_spins model copy);
          copy
    in
    {
      model;
      spins;
      energy = energy_of_spins model spins;
      magnetization = magnetization_of_spins spins;
      rng;
      attempted = 0;
      accepted = 0;
    }

  let copy state =
    {
      state with
      spins = Array.copy state.spins;
      rng = Random.State.copy state.rng;
    }

  let delta_energy state index =
    let spin = state.spins.(index) in
    let neighbor_sum =
      Array.fold_left
        (fun total (neighbor, edge_index) ->
          total +. (state.model.couplings.(edge_index) *. float_of_int state.spins.(neighbor)))
        0.0 state.model.graph.adjacency.(index)
    in
    2.0 *. float_of_int spin *. (state.model.fields.(index) +. neighbor_sum)

  let flip_with_delta state index delta =
    let old_spin = state.spins.(index) in
    state.spins.(index) <- -old_spin;
    state.energy <- state.energy +. delta;
    state.magnetization <- state.magnetization - (2 * old_spin)

  let flip state index = flip_with_delta state index (delta_energy state index)

  let recompute state =
    state.energy <- energy_of_spins state.model state.spins;
    state.magnetization <- magnetization_of_spins state.spins

  let acceptance state =
    if state.attempted = 0 then 0.0
    else float_of_int state.accepted /. float_of_int state.attempted
end

module Metropolis = struct
  let sweep state ~temperature =
    if not (Model.finite temperature) || temperature <= 0.0 then
      invalid_arg "Ising.Metropolis.sweep: temperature must be positive and finite";
    let n = Model.size state.model in
    for _ = 1 to n do
      let index = Random.State.int state.rng n in
      let delta = State.delta_energy state index in
      state.attempted <- state.attempted + 1;
      if delta <= 0.0
         || Random.State.float state.rng 1.0 < exp (-.delta /. temperature)
      then (
        State.flip_with_delta state index delta;
        state.accepted <- state.accepted + 1)
    done
end

module Wolff = struct
  let validate state ~temperature =
    if not (Model.finite temperature) || temperature <= 0.0 then
      invalid_arg "Ising.Wolff: temperature must be positive and finite";
    if not (Array.for_all (fun coupling -> coupling >= 0.0) state.model.couplings) then
      invalid_arg "Ising.Wolff: all couplings must be nonnegative";
    if not (Array.for_all (fun field -> field = 0.0) state.model.fields) then
      invalid_arg "Ising.Wolff: all external fields must be zero"

  let cluster state ~temperature =
    validate state ~temperature;
    let n = Model.size state.model in
    let seed = Random.State.int state.rng n in
    let cluster_spin = state.spins.(seed) in
    let marked = Array.make n false in
    let stack = Stack.create () in
    let add index =
      marked.(index) <- true;
      Stack.push index stack
    in
    add seed;
    let probabilities =
      Array.map
        (fun coupling -> 1.0 -. exp (-2.0 *. coupling /. temperature))
        state.model.couplings
    in
    while not (Stack.is_empty stack) do
      let index = Stack.pop stack in
      Array.iter
        (fun (neighbor, edge_index) ->
          if (not marked.(neighbor)) && state.spins.(neighbor) = cluster_spin
             && Random.State.float state.rng 1.0 < probabilities.(edge_index)
          then add neighbor)
        state.model.graph.adjacency.(index)
    done;
    let cluster_size = ref 0 in
    let delta = ref 0.0 in
    Array.iteri
      (fun index in_cluster ->
        if in_cluster then (
          incr cluster_size;
          Array.iter
            (fun (neighbor, edge_index) ->
              if not marked.(neighbor) then
                delta :=
                  !delta
                  +. (2.0 *. state.model.couplings.(edge_index)
                     *. float_of_int (state.spins.(index) * state.spins.(neighbor))))
            state.model.graph.adjacency.(index)))
      marked;
    Array.iteri
      (fun index in_cluster -> if in_cluster then state.spins.(index) <- -cluster_spin)
      marked;
    state.energy <- state.energy +. !delta;
    state.magnetization <- state.magnetization - (2 * cluster_spin * !cluster_size);
    state.attempted <- state.attempted + 1;
    state.accepted <- state.accepted + 1;
    !cluster_size

  let step state ~temperature = ignore (cluster state ~temperature)
end

module Stats = struct
  type summary = {
    samples : int;
    mean : float;
    standard_error : float;
    integrated_autocorrelation : float;
  }

  let summarize values =
    let n = Array.length values in
    if n = 0 then invalid_arg "Ising.Stats.summarize: empty sample";
    let mean = Array.fold_left ( +. ) 0.0 values /. float_of_int n in
    if n = 1 then
      {
        samples = n;
        mean;
        standard_error = nan;
        integrated_autocorrelation = nan;
      }
    else
      let centered = Array.map (fun value -> value -. mean) values in
      let sum_squares =
        Array.fold_left (fun total value -> total +. (value *. value)) 0.0 centered
      in
      let variance = sum_squares /. float_of_int (n - 1) in
      let c0 = sum_squares /. float_of_int n in
      if c0 = 0.0 then
        {
          samples = n;
          mean;
          standard_error = 0.0;
          integrated_autocorrelation = 1.0;
        }
      else
        let autocorrelation lag =
          let total = ref 0.0 in
          for i = 0 to n - lag - 1 do
            total := !total +. (centered.(i) *. centered.(i + lag))
          done;
          (!total /. float_of_int (n - lag)) /. c0
        in
        let max_lag = min (n - 1) 1000 in
        let rec accumulate lag total =
          if lag > max_lag then total
          else
            let rho = autocorrelation lag in
            if rho <= 0.0 || not (Model.finite rho) then total
            else accumulate (lag + 1) (total +. rho)
        in
        let tau = 1.0 +. (2.0 *. accumulate 1 0.0) in
        {
          samples = n;
          mean;
          standard_error = sqrt (variance *. tau /. float_of_int n);
          integrated_autocorrelation = tau;
        }
end

module Checkpoint = struct
  type payload = {
    magic : string;
    version : int;
    kind : model_kind;
    size : int;
    edges : (int * int) array;
    couplings : float array;
    fields : float array;
    spins : int array;
    energy : float;
    magnetization : int;
    rng : Random.State.t;
    attempted : int;
    accepted : int;
    step : int;
  }

  let magic = "ising-simulation-checkpoint"
  let version = 2

  let save path state ~step =
    let payload =
      {
        magic;
        version;
        kind = state.model.kind;
        size = Model.size state.model;
        edges = Array.copy state.model.graph.edges;
        couplings = Array.copy state.model.couplings;
        fields = Array.copy state.model.fields;
        spins = Array.copy state.spins;
        energy = state.energy;
        magnetization = state.magnetization;
        rng = Random.State.copy state.rng;
        attempted = state.attempted;
        accepted = state.accepted;
        step;
      }
    in
    let channel = open_out_bin path in
    Fun.protect
      ~finally:(fun () -> close_out_noerr channel)
      (fun () -> Marshal.to_channel channel payload [])

  let load path =
    let channel = open_in_bin path in
    Fun.protect
      ~finally:(fun () -> close_in_noerr channel)
      (fun () ->
        let payload = (Marshal.from_channel channel : payload) in
        if payload.magic <> magic || payload.version <> version then
          invalid_arg "Ising.Checkpoint.load: incompatible checkpoint";
        let model =
          Model.of_graph ~kind:payload.kind ~couplings:payload.couplings
            ~fields:payload.fields
            (Graph.create ~size:payload.size ~edges:payload.edges)
        in
        let state = State.create model ~seed:0 ~initial:(`Spins payload.spins) () in
        let energy_tolerance = 1e-9 *. max 1.0 (abs_float payload.energy) in
        if abs_float (state.energy -. payload.energy) > energy_tolerance
           || state.magnetization <> payload.magnetization
        then invalid_arg "Ising.Checkpoint.load: inconsistent observables";
        state.energy <- payload.energy;
        let state =
          {
            state with
            rng = payload.rng;
            attempted = payload.attempted;
            accepted = payload.accepted;
          }
        in
        (state, payload.step))
end
