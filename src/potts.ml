type model = {
  q : int;
  graph : Ising.graph;
  couplings : float array;
  fields : float array array;
  kind : Ising.model_kind;
}

type state = {
  model : model;
  spins : int array;
  mutable energy : float;
  counts : int array;
  rng : Random.State.t;
  mutable attempted : int;
  mutable accepted : int;
}

let validate_q q =
  if q < 2 then invalid_arg "Potts: q must be at least 2"

module Model = struct
  type t = model

  let zero_fields q size = Array.init size (fun _ -> Array.make q 0.0)

  let of_graph ?(kind = Ising.Arbitrary) ~q ~couplings ~fields graph =
    validate_q q;
    if Array.length couplings <> Array.length graph.Ising.edges then
      invalid_arg "Potts.Model.of_graph: one coupling is required per edge";
    if Array.length fields <> graph.Ising.size then
      invalid_arg "Potts.Model.of_graph: one field array is required per site";
    Array.iter
      (fun site_fields ->
        if Array.length site_fields <> q then
          invalid_arg "Potts.Model.of_graph: one field is required per site and state";
        if not (Array.for_all Ising.Model.finite site_fields) then
          invalid_arg "Potts.Model.of_graph: fields must be finite")
      fields;
    if not (Array.for_all Ising.Model.finite couplings) then
      invalid_arg "Potts.Model.of_graph: couplings must be finite";
    (match kind with
    | Ising.Arbitrary -> ()
    | Ising.Square (width, height) ->
        if width < 2 || height < 2 || width * height <> graph.Ising.size then
          invalid_arg "Potts.Model.of_graph: inconsistent square metadata");
    {
      q;
      graph;
      couplings = Array.copy couplings;
      fields = Array.map Array.copy fields;
      kind;
    }

  let of_bonds ~q ~size ~fields bonds =
    let edges = Array.map (fun (a, b, _) -> (a, b)) bonds in
    let couplings = Array.map (fun (_, _, coupling) -> coupling) bonds in
    of_graph ~q ~couplings ~fields (Ising.Graph.create ~size ~edges)

  let create_with_fields ~q ~width ~height ~j ~fields =
    if width < 2 || height < 2 then
      invalid_arg "Potts.Model.create: width and height must be at least 2";
    if not (Ising.Model.finite j) then
      invalid_arg "Potts.Model.create: coupling must be finite";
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
    of_graph ~q ~kind:(Ising.Square (width, height)) ~couplings ~fields
      (Ising.Graph.create ~size:n ~edges)

  let create ~q ~width ~height ~j ~field =
    let fields =
      Array.init (width * height) (fun _ ->
          Array.init q (fun state -> if state = 0 then field else 0.0))
    in
    create_with_fields ~q ~width ~height ~j ~fields

  let size model = model.graph.Ising.size
  let bond_count model = Array.length model.graph.Ising.edges

  let index model ~x ~y =
    match model.kind with
    | Ising.Arbitrary -> invalid_arg "Potts.Model.index: model is not a square lattice"
    | Ising.Square (width, height) ->
        if x < 0 || x >= width || y < 0 || y >= height then
          invalid_arg "Potts.Model.index: coordinate outside lattice";
        x + (y * width)

  let swendsen_wang_compatible model =
    Array.for_all (fun coupling -> coupling >= 0.0) model.couplings
    && Array.for_all
         (fun site_fields -> Array.for_all (fun field -> field = 0.0) site_fields)
         model.fields
end

module Model_file = struct
  type field_directive =
    | Uniform of int * float
    | Override of int * int * float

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

  let apply_fields path q fields directives =
    let check_state state =
      if state < 0 || state >= q then
        failwith (Printf.sprintf "%s: field state outside 0..%d: %d" path (q - 1) state)
    in
    List.iter
      (fun directive ->
        match directive with
        | Uniform (state, value) ->
            check_state state;
            Array.iter (fun site_fields -> site_fields.(state) <- value) fields
        | Override (site, state, value) ->
            if site < 0 || site >= Array.length fields then
              failwith (Printf.sprintf "%s: field site outside graph: %d" path site);
            check_state state;
            fields.(site).(state) <- value)
      directives

  let load path =
    let q = ref None in
    let square = ref None in
    let sites = ref None in
    let coupling = ref 1.0 in
    let temperature = ref None in
    let edges = ref [] in
    let field_directives = ref [] in
    let channel = open_in path in
    let finish () =
      let q_value =
        match !q with
        | None -> failwith (path ^ ": missing potts directive")
        | Some value -> value
      in
      let fields size =
        let values = Model.zero_fields q_value size in
        apply_fields path q_value values (List.rev !field_directives);
        values
      in
      let model =
        match (!square, !sites) with
        | Some _, Some _ -> failwith (path ^ ": use only one of square or sites")
        | Some (width, height), None ->
            if !edges <> [] then failwith (path ^ ": square models cannot declare edges");
            Model.create_with_fields ~q:q_value ~width ~height ~j:!coupling
              ~fields:(fields (width * height))
        | None, Some size ->
            Model.of_bonds ~q:q_value ~size ~fields:(fields size)
              (Array.of_list (List.rev !edges))
        | None, None -> failwith (path ^ ": missing square or sites directive")
      in
      let temperature_value =
        match !temperature with
        | None -> failwith (path ^ ": missing temperature directive")
        | Some value -> value
      in
      if not (Ising.Model.finite temperature_value) || temperature_value <= 0.0 then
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
              | [ "potts"; value ] ->
                  if !q <> None then error path line_number "duplicate potts directive";
                  q := Some (parse_int path line_number value)
              | [ "square"; width; height ] ->
                  if !square <> None then error path line_number "duplicate square directive";
                  square :=
                    Some
                      ( parse_int path line_number width,
                        parse_int path line_number height )
              | [ "sites"; size ] ->
                  if !sites <> None then error path line_number "duplicate sites directive";
                  sites := Some (parse_int path line_number size)
              | [ "coupling"; value ] -> coupling := parse_float path line_number value
              | [ "field"; state; value ] ->
                  field_directives :=
                    Uniform
                      (parse_int path line_number state, parse_float path line_number value)
                    :: !field_directives
              | [ "field"; site; state; value ] ->
                  field_directives :=
                    Override
                      ( parse_int path line_number site,
                        parse_int path line_number state,
                        parse_float path line_number value )
                    :: !field_directives
              | [ "edge"; a; b; value ] ->
                  edges :=
                    ( parse_int path line_number a,
                      parse_int path line_number b,
                      parse_float path line_number value )
                    :: !edges
              | [ "temperature"; value ] ->
                  temperature := Some (parse_float path line_number value)
              | _ -> error path line_number ("invalid directive: " ^ line));
              read (line_number + 1)
        in
        read 1)
end

module State = struct
  type t = state

  let validate_spins q spins =
    Array.iter
      (fun spin ->
        if spin < 0 || spin >= q then
          invalid_arg (Printf.sprintf "Potts.State: spins must be in 0..%d" (q - 1)))
      spins

  let counts_of_spins q spins =
    validate_q q;
    let counts = Array.make q 0 in
    Array.iter
      (fun spin ->
        if spin < 0 || spin >= q then
          invalid_arg (Printf.sprintf "Potts.State: spins must be in 0..%d" (q - 1));
        counts.(spin) <- counts.(spin) + 1)
      spins;
    counts

  let energy_of_spins model spins =
    if Array.length spins <> Model.size model then
      invalid_arg "Potts.State.energy_of_spins: wrong spin count";
    validate_spins model.q spins;
    let energy = ref 0.0 in
    Array.iteri
      (fun edge_index (a, b) ->
        if spins.(a) = spins.(b) then
          energy := !energy -. model.couplings.(edge_index))
      model.graph.Ising.edges;
    Array.iteri
      (fun site spin -> energy := !energy -. model.fields.(site).(spin))
      spins;
    !energy

  let magnetization_of_counts ~size q counts =
    if size <= 0 || Array.length counts <> q then
      invalid_arg "Potts.State.magnetization_of_counts: inconsistent counts";
    let largest = Array.fold_left max 0 counts in
    float_of_int ((q * largest) - size) /. float_of_int (size * (q - 1))

  let magnetization_of_spins q spins =
    magnetization_of_counts ~size:(Array.length spins) q (counts_of_spins q spins)

  let create ?(initial = `Hot) model ~seed () =
    let rng = Random.State.make [| seed |] in
    let spins =
      match initial with
      | `Hot -> Array.init (Model.size model) (fun _ -> Random.State.int rng model.q)
      | `Cold spin ->
          if spin < 0 || spin >= model.q then
            invalid_arg "Potts.State.create: cold spin outside state range";
          Array.make (Model.size model) spin
      | `Spins values ->
          if Array.length values <> Model.size model then
            invalid_arg "Potts.State.create: wrong spin count";
          let copy = Array.copy values in
          validate_spins model.q copy;
          copy
    in
    {
      model;
      spins;
      energy = energy_of_spins model spins;
      counts = counts_of_spins model.q spins;
      rng;
      attempted = 0;
      accepted = 0;
    }

  let copy state =
    {
      state with
      spins = Array.copy state.spins;
      counts = Array.copy state.counts;
      rng = Random.State.copy state.rng;
    }

  let delta_energy state index candidate =
    if index < 0 || index >= Array.length state.spins then
      invalid_arg "Potts.State.delta_energy: site outside graph";
    if candidate < 0 || candidate >= state.model.q then
      invalid_arg "Potts.State.delta_energy: candidate outside state range";
    let old = state.spins.(index) in
    let bond_delta = ref 0.0 in
    Array.iter
      (fun (neighbor, edge_index) ->
        let before = if state.spins.(neighbor) = old then 1.0 else 0.0 in
        let after = if state.spins.(neighbor) = candidate then 1.0 else 0.0 in
        bond_delta :=
          !bond_delta +. (state.model.couplings.(edge_index) *. (before -. after)))
      state.model.graph.Ising.adjacency.(index);
    !bond_delta +. state.model.fields.(index).(old)
    -. state.model.fields.(index).(candidate)

  let set_with_delta state index candidate delta =
    let old = state.spins.(index) in
    if old <> candidate then (
      state.counts.(old) <- state.counts.(old) - 1;
      state.counts.(candidate) <- state.counts.(candidate) + 1;
      state.spins.(index) <- candidate);
    state.energy <- state.energy +. delta

  let set state index candidate =
    set_with_delta state index candidate (delta_energy state index candidate)

  let recompute state =
    state.energy <- energy_of_spins state.model state.spins;
    let counts = counts_of_spins state.model.q state.spins in
    Array.blit counts 0 state.counts 0 state.model.q

  let magnetization state =
    magnetization_of_counts ~size:(Model.size state.model) state.model.q state.counts

  let state_fractions state =
    let size = float_of_int (Model.size state.model) in
    Array.map (fun count -> float_of_int count /. size) state.counts

  let acceptance state =
    if state.attempted = 0 then 0.0
    else float_of_int state.accepted /. float_of_int state.attempted
end

let validate_temperature name temperature =
  if not (Ising.Model.finite temperature) || temperature <= 0.0 then
    invalid_arg (name ^ ": temperature must be positive and finite")

module Metropolis = struct
  let sweep state ~temperature =
    validate_temperature "Potts.Metropolis.sweep" temperature;
    let n = Model.size state.model in
    for _ = 1 to n do
      let index = Random.State.int state.rng n in
      let old = state.spins.(index) in
      let candidate = Random.State.int state.rng (state.model.q - 1) in
      let candidate = if candidate >= old then candidate + 1 else candidate in
      let delta = State.delta_energy state index candidate in
      state.attempted <- state.attempted + 1;
      if delta <= 0.0
         || Random.State.float state.rng 1.0 < exp (-.delta /. temperature)
      then (
        State.set_with_delta state index candidate delta;
        state.accepted <- state.accepted + 1)
    done
end

module Heat_bath = struct
  let sweep state ~temperature =
    validate_temperature "Potts.Heat_bath.sweep" temperature;
    let n = Model.size state.model in
    let q = state.model.q in
    for _ = 1 to n do
      let index = Random.State.int state.rng n in
      let deltas = Array.init q (fun candidate -> State.delta_energy state index candidate) in
      let minimum = Array.fold_left min deltas.(0) deltas in
      let weights =
        Array.map (fun delta -> exp (-.(delta -. minimum) /. temperature)) deltas
      in
      let total = Array.fold_left ( +. ) 0.0 weights in
      let draw = Random.State.float state.rng total in
      let rec choose candidate cumulative =
        let cumulative = cumulative +. weights.(candidate) in
        if candidate = q - 1 || draw < cumulative then candidate
        else choose (candidate + 1) cumulative
      in
      let candidate = choose 0 0.0 in
      State.set_with_delta state index candidate deltas.(candidate);
      state.attempted <- state.attempted + 1;
      state.accepted <- state.accepted + 1
    done
end

module Swendsen_wang = struct
  let validate state ~temperature =
    validate_temperature "Potts.Swendsen_wang.step" temperature;
    if not (Array.for_all (fun coupling -> coupling >= 0.0) state.model.couplings) then
      invalid_arg "Potts.Swendsen_wang.step: all couplings must be nonnegative";
    if not (Model.swendsen_wang_compatible state.model) then
      invalid_arg "Potts.Swendsen_wang.step: all external fields must be zero"

  let step state ~temperature =
    validate state ~temperature;
    let n = Model.size state.model in
    let parent = Array.init n (fun index -> index) in
    let sizes = Array.make n 1 in
    let rec find index =
      let parent_index = parent.(index) in
      if parent_index = index then index
      else
        let root = find parent_index in
        parent.(index) <- root;
        root
    in
    let union left right =
      let left = find left in
      let right = find right in
      if left <> right then
        if sizes.(left) < sizes.(right) then (
          parent.(left) <- right;
          sizes.(right) <- sizes.(right) + sizes.(left))
        else (
          parent.(right) <- left;
          sizes.(left) <- sizes.(left) + sizes.(right))
    in
    Array.iteri
      (fun edge_index (a, b) ->
        if state.spins.(a) = state.spins.(b)
           && Random.State.float state.rng 1.0
              < 1.0 -. exp (-.state.model.couplings.(edge_index) /. temperature)
        then union a b)
      state.model.graph.Ising.edges;
    let cluster_states = Array.make n (-1) in
    for index = 0 to n - 1 do
      let root = find index in
      if cluster_states.(root) < 0 then
        cluster_states.(root) <- Random.State.int state.rng state.model.q;
      state.spins.(index) <- cluster_states.(root)
    done;
    State.recompute state;
    state.attempted <- state.attempted + 1;
    state.accepted <- state.accepted + 1
end

module Checkpoint = struct
  type payload = {
    magic : string;
    version : int;
    q : int;
    kind : Ising.model_kind;
    size : int;
    edges : (int * int) array;
    couplings : float array;
    fields : float array array;
    spins : int array;
    energy : float;
    counts : int array;
    rng : Random.State.t;
    attempted : int;
    accepted : int;
    step : int;
  }

  let magic = "potts-simulation-checkpoint"
  let version = 1

  let save path state ~step =
    let payload =
      {
        magic;
        version;
        q = state.model.q;
        kind = state.model.kind;
        size = Model.size state.model;
        edges = Array.copy state.model.graph.Ising.edges;
        couplings = Array.copy state.model.couplings;
        fields = Array.map Array.copy state.model.fields;
        spins = Array.copy state.spins;
        energy = state.energy;
        counts = Array.copy state.counts;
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
          invalid_arg "Potts.Checkpoint.load: incompatible checkpoint";
        let model =
          Model.of_graph ~q:payload.q ~kind:payload.kind ~couplings:payload.couplings
            ~fields:payload.fields
            (Ising.Graph.create ~size:payload.size ~edges:payload.edges)
        in
        let state = State.create model ~seed:0 ~initial:(`Spins payload.spins) () in
        let energy_tolerance = 1e-9 *. max 1.0 (abs_float payload.energy) in
        if abs_float (state.energy -. payload.energy) > energy_tolerance
           || state.counts <> payload.counts
        then invalid_arg "Potts.Checkpoint.load: inconsistent observables";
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
