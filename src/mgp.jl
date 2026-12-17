using PartiallyObservedMarkovProcesses: pomp

const MgpDict = Dict{Symbol,Any}
const FuncMap = Dict{Tuple{Int,Int},Vector{Symbol}}

include("parse_mgp.jl")
include("switchblock.jl")

macro mgp_filter(args...)
    expr = mgp_filter_def(args...)
    esc(:(Base.@__doc__ $expr))
end

mgp_filter_def(args::Expr...) = begin
    dict = mgp_defaults()
    parse_mgp_spec!(dict, args...)
    modname = pop!(dict,:name,Symbol(:MGP_,gensym()))
    ## first pass
    process_demes!(dict)
    process_jumps!(dict)
    ## second pass
    make_rprocessfn!(dict)
    make_init_state!(dict)
    make_rinitfn!(dict)
    make_logdmeasure!(dict)
    make_knowledge!(dict)
    decls = peelblock.(dict[:decls])
    mdoc = Expr(:block, Expr(:meta, :doc), modname)
    Expr(:toplevel,
         Expr(:module, true, modname,
              Expr(:block, decls...)),
         mdoc, modname)
end

mgp_defaults() = begin
    MgpDict(
        :type => :soft,
        :rh => :rh,
        :demes => :((default,)),
        :state => :(),
        :eventmap => FuncMap(),
        :movemap => FuncMap(),
        :logdmeasure => :((;_...) -> zero(Prob)),
        :knowledge => quote
            function(v; deme, type, time)
                if ismissing(deme)
                    false
                else
                    demekron!(v,deme)
                    true
                end
            end
        end,
        :decls => Expr[
            :(using PhyloPOMP),
            :(using PhyloPOMP: Name, Time, Prob, Root, Node, Sample),
        ],
    )
end

process_demes!(dict) = begin
    @assert haskey(dict,:demes) "demes not specified"
    @assert isexpr(dict[:demes],:tuple) "demes should be specified as a tuple"
    dict[:demes] = dict[:demes].args
    state = dict[:state]
    dict[:demeoccfn] = fname = :deme_occupancy
    @assert haskey(dict,fname) "deme_occupancy not specified"
    demeocc = pop!(dict,fname)
    defn = quote
        const $fname = function($state,)
            $demeocc
        end
    end
    push!(dict[:decls],:(@eval @demes(DemeSet, $(dict[:demes]...))))
    push!(dict[:decls],defn)
    nothing
end

process_jumps!(dict) = begin
    type = dict[:type]
    @assert type ∈ (:soft,:hard) "unrecognized filter-type `$type`."
    jumps = get(dict, :jumps, MgpDict())
    names = keys(jumps)
    for name ∈ names
        jump = jumps[name]
        jump[:name] = name
        process_jump!(type, jump, dict)
    end
    nothing
end

process_jump!(type, jump, dict) = begin
    process_ratefn!(jump, dict)
    process_popmovefn!(jump, dict)
    process_regpifn!(type, jump, dict)
    if haskey(jump, :regmoves) && !isempty(jump[:regmoves])
        jump[:has_reg] = true
        process_moves!(:regmoves, jump, dict)
    end
    if haskey(jump, :singmoves)
        process_moves!(:singmoves, jump, dict)
    end
    nothing
end

## construct one rate-function per jump and store in the dictionary
process_ratefn!(jump, dict) = begin
    @assert haskey(jump,:rate) "no rate specified for jump $name"
    rate = pop!(jump,:rate)
    state = dict[:state]
    vars = setdiff(extract_symbols(rate),extract_symbols(state),(:t,))
    jump[:ratefn] = fname = Symbol(:rate_,jump[:name])
    defn = quote
        const $fname = function(t, $state; $(vars...), _...)
            $rate
        end
    end
    push!(dict[:decls],defn)
    nothing
end

## construct one popmove-function per jump and store in the dictionary
process_popmovefn!(jump, dict) = begin
    if haskey(jump,:popmove)
        move = (pop!(jump,:popmove),)
    else
        move = ()
    end
    state = dict[:state]
    vars = setdiff(extract_symbols(move),extract_symbols(state),(:t,))
    jump[:popmovefn] = fname = Symbol(:popmove_,jump[:name])
    defn = quote
        const $fname = function(t, $state; $(vars...), _...)
            $(move...)
            $state
        end
    end
    push!(dict[:decls],defn)
    nothing
end

## construct one regpi-function per jump and store in the dictionary
process_regpifn!(type, jump, dict) = begin
    @assert type ∈ (:soft,:hard) "unrecognized filter-type `$type`."
    state = dict[:state]
    enns = dict[:enns]
    ells = dict[:ells]
    prop = pop!(jump, :regpi, one(Prob))
    jump[:regpifn] = fname = Symbol(:regpi_,jump[:name])
    if type == :soft
        vars = setdiff(
            extract_symbols(prop),
            extract_symbols(state),extract_symbols(enns),extract_symbols(ells),
        )
        defn = quote
            const $fname = function($state, $enns, $ells; $(vars...), _...)
                $prop
            end
        end
    else
        rh = dict[:rh]
        vars = setdiff(
            extract_symbols(prop),
            extract_symbols(state),extract_symbols(enns),extract_symbols(ells),
            extract_symbols(rh),
        )
        defn = quote
            const $fname = function($state, $enns, $ells, $rh; $(vars...), _...)
                $prop
            end
        end
    end
    push!(dict[:decls],defn)
    nothing
end

process_moves!(class, jump, dict) = begin
    @assert class ∈ (:regmoves,:singmoves)
    moves = get(jump, class, MgpDict())
    names = keys(moves)
    for name ∈ names
        move = moves[name]
        move[:name] = Symbol(jump[:name],:_,class,:_,name)
        process_move!(move, jump, dict)
    end
    nothing
end

process_move!(move, jump, dict) = begin
    process_boostfn!(move, dict)
    @assert haskey(move, :type) "no move-type specified in move $(move[:name])"
    type = move[:type]
    @assert type ∈ (:id,:swap,:fork,:chop) "unknown type $type in move $(move[:name])."
    if type == :id
        process_id_propfn!(move, jump, dict)
        process_id_movefn!(move, jump, dict)
    elseif type == :swap
        process_swap_propfn!(move, jump, dict)
        process_swap_movefn!(move, jump, dict)
    elseif type == :fork
        process_fork_propfn!(move, jump, dict)
        process_fork_movefn!(move, jump, dict)
    elseif type == :chop
        move[:signature] = eval(pop!(move,:signature))
        process_chop_propfn!(move, jump, dict)
        process_chop_movefn!(move, jump, dict)
    end
    delete!(move, :signature)
    nothing
end

## construct the boost function for a move
process_boostfn!(move, dict) = begin
    move[:boostfn] = fname = Symbol(:boost_,move[:name])
    boost = pop!(move, :boost, one(Prob))
    enns = dict[:enns]
    ells = dict[:ells]
    defn = quote
        const $fname = function($enns, $ells)
            local p = $boost
            Prob(p)
        end
    end
    push!(dict[:decls],defn)
    nothing
end

## construct the proposal function for an id (null) move
process_id_propfn!(move, jump, dict) = begin
    fname = Symbol(:pi_,move[:name])
    from = get(jump, :from, nothing)
    defn = if isnothing(from)
        quote
            const $fname = function(enns, ells, rh)
                one(Prob)
            end
        end
    else
        quote
            const $fname = function(enns, ells, rh)
                local i = Int($from)
                Prob(1+enns[i]-ells[i])
            end
        end
    end
    push!(dict[:decls],defn)
    if !haskey(jump, :propfuns)
        jump[:propfuns] = Symbol[]
    end
    push!(jump[:propfuns], fname)
    nothing
end

## construct the proposal function for a swap move
process_swap_propfn!(move, jump, dict) = begin
    fname = Symbol(:pi_,move[:name])
    from = jump[:from]
    to = move[:to]
    defn = quote
        const $fname = function(enns, ells, rh)
            sum(@view(rh[Int($to),:]))::Prob
        end
    end
    push!(dict[:decls],defn)
    if !haskey(jump, :propfuns)
        jump[:propfuns] = Symbol[]
    end
    push!(jump[:propfuns], fname)
    nothing
end

process_id_movefn!(move, jump, dict) = begin
    demeoccfn = dict[:demeoccfn]
    popmovefn = jump[:popmovefn]
    boostfn = pop!(move,:boostfn)
    from = get(jump, :from, nothing)
    fname = Symbol(:move_id_,move[:name])
    defn = if isnothing(from)
        quote
            const $fname = function(t, state; kwargs...)
                state = $popmovefn(t, state; kwargs...)
                one(Prob), state
            end
        end
    else
        quote
            const $fname = function(t, cols, state, rh, alllins; kwargs...)
                state = $popmovefn(t, state; kwargs...)
                local enns = $demeoccfn(state)
                local ells = ell(cols)
                local boost = $boostfn(enns, ells)
                boost, state
            end
        end
    end
    push!(dict[:decls],defn)
    if !haskey(jump, :movefuns)
        jump[:movefuns] = Symbol[]
    end
    push!(jump[:movefuns], fname)
    nothing
end

process_swap_movefn!(move, jump, dict) = begin
    demeoccfn = dict[:demeoccfn]
    popmovefn = jump[:popmovefn]
    boostfn = pop!(move,:boostfn)
    from = jump[:from]
    to = pop!(move,:to)
    move[:movefn] = fname = Symbol(:move_swap_,move[:name])
    defn = quote
        const $fname = function(t, cols, state, rh::AbstractArray{F,2}, alllins; kwargs...) where F
            state = $popmovefn(t, state; kwargs...)
            local enns = $demeoccfn(state)
            local to = Int($to)
            local b,_,p = rcateg(@view(rh[to,:]), true)
            local ells = swap!(cols, $from, $to, alllins[b])
            local boost = $boostfn(enns, ells)
            boost/p, state
        end
    end
    push!(dict[:decls],defn)
    if !haskey(jump, :movefuns)
        jump[:movefuns] = Symbol[]
    end
    push!(jump[:movefuns], fname)
    nothing
end

process_fork_propfn!(move, jump, dict) = begin
    signature = (0,2)
    fname = Symbol(:prop_fork_,move[:name])
    from = jump[:from]
    to = move[:to].args
    ratefn = jump[:ratefn]
    defn = quote
        const $fname = function(
            node::GenealNode, cols::Coloring,
            state::NamedTuple, t::Time; kwargs...)
            if node.parlin ∈ cols[$from]
                local rate = $ratefn(t, state; kwargs...)::Prob
                local p = branch_options_prop($(to[1]), $(to[2]), node.present)::Prob
                rate*p
            else
                zero(Prob)
            end
        end
    end
    push!(dict[:decls],defn)
    if !haskey(dict[:eventmap], signature)
        dict[:eventmap][signature] = Symbol[]
    end
    push!(dict[:eventmap][signature], fname)
    nothing
end

process_fork_movefn!(move, jump, dict) = begin
    signature = (0,2)
    fname = Symbol(:move_fork_,move[:name])
    from = jump[:from]
    to = move[:to].args
    boostfn = pop!(move,:boostfn)
    ratefn = jump[:ratefn]
    demeoccfn = dict[:demeoccfn]
    popmovefn = jump[:popmovefn]
    defn = quote
        const $fname = function(
            node::GuideNode, cols::Coloring, state::S, t::Time;
            kwargs...) where {S <: NamedTuple}
            if node.parlin ∈ cols[$from]
                local rate = $ratefn(t, state; kwargs...)::Prob
                local s = $popmovefn(t, state; kwargs...)::S
                local enns = $demeoccfn(s)
                local i, j, p = branch_options_move($(to[1]), $(to[2]), node.present)
                local ells = fork!(cols,$from,node.parlin,(i,j),node.chillins)
                local boost = $boostfn(enns, ells)::Prob
                local ll::Prob = log(rate*boost/p)
                return (ll, s)
            else
                return (Prob(-Inf), state)
            end
        end
    end
    push!(dict[:decls],defn)
    if !haskey(dict[:movemap], signature)
        dict[:movemap][signature] = Symbol[]
    end
    push!(dict[:movemap][signature], fname)
    nothing
end

process_chop_propfn!(move, jump, dict) = begin
    signature = move[:signature]
    from = jump[:from]
    ratefn = jump[:ratefn]
    demeoccfn = dict[:demeoccfn]
    fname = Symbol(:prop_chop_,move[:name])
    defn = quote
        const $fname = function(
            node::GuideNode, cols::Coloring,
            state::NamedTuple, t::Time; kwargs...)
            if node.parlin ∈ cols[$from]
                local rate = $ratefn(t, state; kwargs...)::Prob
                rate
            else
                zero(Prob)
            end
        end
    end
    push!(dict[:decls], defn)
    if !haskey(dict[:eventmap], signature)
        dict[:eventmap][signature] = Symbol[]
    end
    push!(dict[:eventmap][signature], fname)
    nothing
end

process_chop_movefn!(move, jump, dict) = begin
    signature = move[:signature]
    from = jump[:from]
    to = pop!(move, :to, nothing)
    boostfn = pop!(move,:boostfn)
    ratefn = jump[:ratefn]
    popmovefn = jump[:popmovefn]
    demeoccfn = dict[:demeoccfn]
    op = if isnothing(to)
        :(chop!(cols, $from, node.parlin))
    else
        :(chop!(cols, $from, node.parlin, $to, node.chillins[1]))
    end
    fname = Symbol(:move_chop_,move[:name])
    defn = quote
        const $fname = function(
            node::GuideNode, cols::Coloring,
            state::S, t::Time; kwargs...) where {S <: NamedTuple}
            if node.parlin ∈ cols[$from]
                local rate = $ratefn(t, state; kwargs...)::Prob
                local s = $popmovefn(t, state; kwargs...)::S
                local enns = $demeoccfn(s)
                local ells = $op
                local boost = $boostfn(enns,ells)::Prob
                return (log(rate*boost), s)
            else
                return (Prob(-Inf), state)
            end
        end
    end
    push!(dict[:decls],defn)
    if !haskey(dict[:movemap], signature)
        dict[:movemap][signature] = Symbol[]
    end
    push!(dict[:movemap][signature], fname)
    nothing
end

make_rprocessfn!(dict) = begin
    regpart = make_regular_part!(dict)
    singpart = make_singular_part!(dict)
    delete!(dict, :jumps)
    defn = quote
        const rprocessfn = function(
            ;t::Time, dt::Time, guide::Guide,
            node::Integer, ll::Prob, live::Bool,
            cols::Coloring, state::NamedTuple, kwargs...,)
            if live
                cols = copy(cols)
                live, ll, state = $singpart(
                    cols, state, guide, node, t;
                    kwargs...,
                )
            else
                ll = Prob(-Inf)
            end
            if live && dt > 0
                local ll1
                ll1, state = $regpart(
                    cols, state, guide, node, t, t+dt;
                    kwargs...,
                )
                ll += ll1
            end
            (;node = node+1, ll, live, cols, state)
        end
    end
    push!(dict[:decls],defn)
    nothing
end

make_regular_part!(dict) = begin
    eventratesfn, nj = make_regeventratefn!(dict)
    regmovefn = make_regmovefn!(dict)
    fname = :regular_part!
    defn = quote
        const $fname = function(
            cols::Coloring, state::NamedTuple, guide::Guide,
            n::Integer, t::Time, tf::Time; kwargs...,)
            local node = guide[n]
            local alpha = Vector{Prob}(undef,$nj)
            local pi = Vector{Prob}(undef,$nj)
            local rh = relhaz_alloc(guide, n)
            local step::Time = 0
            local decay::Prob = 0
            local ll::Prob = 0
            while t < tf
                decay = $eventratesfn(alpha, pi, t, state, cols, rh, guide, n; kwargs...,)::Prob
                local k, s = rcateg(alpha)
                step = -log(rand())/s
                if k > 0 && t+step < tf
                    local ll1
                    t += step
                    relhaz!(rh, t, guide, n)
                    ll1, state = $regmovefn(k, t, node, cols, state, rh; kwargs...)
                    ll += ll1 - (decay*step + log(pi[k]))
                else
                    step = tf - t
                    ll -= decay*step
                    break
                end
            end
            ll, state
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_regeventratefn!(dict) = begin
    jumps = filter(
        x -> haskey(x.second,:has_reg),
        get(dict, :jumps, MgpDict())
    )
    nj = length(jumps)
    type = dict[:type]
    @assert type ∈ (:soft,:hard) "unrecognized filter-type `$type`."
    mpieces = map(enumerate(values(jumps))) do (i,jump)
        ratefn = jump[:ratefn]
        propfn = pop!(jump,:regpifn)
        if type == :soft
            quote
                rate += r = $ratefn(t, state; kwargs...)::Prob
                pi[$i] = $propfn(state, enns, ells; kwargs...)::Prob
                alpha[$i] = r*pi[$i]
            end
        else
            quote
                rate += r = $ratefn(t, state; kwargs...)::Prob
                pi[$i] = $propfn(state, enns, ells, rh; kwargs...)::Prob
                alpha[$i] = r*pi[$i]
            end
        end
    end
    jumps = filter(
        x -> !haskey(x.second,:has_reg),
        get(dict, :jumps, MgpDict())
    )
    dpieces = map(values(jumps)) do jump
        ratefn = jump[:ratefn]
        quote
            rate += $ratefn(t, state; kwargs...)::Prob
        end
    end
    demeoccfn = dict[:demeoccfn]
    fname = :reg_event_rates!
    defn = if type == :soft
        quote
            const $fname = function(alpha, pi, t, state, cols, rh, guide, n; kwargs...)
                local rate::Prob = 0
                local enns = $demeoccfn(state)
                local ells = ell(cols)
                $(mpieces...)
                $(dpieces...)
                rate-sum(alpha)
            end
        end
    else
        quote
            const $fname = function(alpha, pi, t, state, cols, rh, guide, n; kwargs...)
                local rate::Prob = 0
                local enns = $demeoccfn(state)
                local ells = ell(cols)
                relhaz!(rh, t, guide, n)
                $(mpieces...)
                $(dpieces...)
                rate-sum(alpha)
            end
        end
    end
    push!(dict[:decls],defn)
    fname, nj
end

make_regmovefn!(dict) = begin
    jumps = filter(
        x -> haskey(x.second,:has_reg),
        get(dict, :jumps, MgpDict())
    )
    names = keys(jumps)
    items = map(enumerate(names)) do (k,name)
        fun = make_regmovefn!(jumps[name], dict)
        cond = :((k == $k))
        call = :((ll, state) = $fun(t, node, cols, state, rh; kwargs...))
        (cond, call)
    end
    fname = :regular_move!
    body = switchblock(
        items...,
        :(error("unreachable condition in `$fname` function"))
    )
    defn = quote
        const $fname = function(k, t, node, cols, state, rh; kwargs...)
            local ll::Prob
            $body
            ll, state
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_regmovefn!(jump, dict) = begin
    propfuns = pop!(jump, :propfuns)
    movefuns = pop!(jump, :movefuns)
    demeoccfn = dict[:demeoccfn]
    from = get(jump, :from, nothing)
    body = if length(movefuns) > 1
        @assert !isnothing(from)
        quote
            local movefuns = ($(movefuns...),)
            local enns = $demeoccfn(state)
            local ells = ell(cols)
            local from = Int($from)
            local lins = collect(cols[from])
            local slots = node[lins]
            local rhaz = view(rh,from,:,slots)
            local alpha = [f(enns, ells, rhaz)::Prob
                           for f ∈ ($(propfuns...),)]
            local k,_,p = rcateg(alpha, true)
            local lik, s
            if k > 0
                lik, s = movefuns[k](t, cols, state, rhaz, lins; kwargs...)
                lik /= p
            else
                lik = zero(Prob)
                s = state
            end
        end
    elseif isnothing(from)
        movefun = only(movefuns)
        quote
            local lik, s = $(movefun)(t, state; kwargs...)
        end
    else
        movefun = only(movefuns)
        quote
            local from = Int($from)
            local lins = collect(cols[from])
            local slots = node[lins]
            local rhaz = view(rh,from,:,slots)
            local lik, s = $(movefun)(t, cols, state, rhaz, lins; kwargs...)
        end
    end
    fname = Symbol(:regmove_,jump[:name])
    defn = quote
        const $fname = function(t, node, cols, state, rh; kwargs...)
            $body
            log(lik), s
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_singular_part!(dict) = begin
    rootfn = make_singular_rootfn!(dict)
    singmovefn = make_singmovefn!(dict)
    demeoccfn = dict[:demeoccfn]
    fname = :singular_part!
    defn = quote
        const $fname = function(
            cols::Coloring, state::NamedTuple, guide::Guide,
            n::Integer, t::Time; kwargs...)
            local ll::Prob = -Inf
            local enns = $demeoccfn(state)
            local ells = ell(cols)
            local live = isalive(enns, ells)
            if live
                local node = guide[n]
                local nchild = length(node.chillins)
                if node.type == PhyloPOMP.Root
                    @assert nchild==1 "a root should have exactly one child"
                    live, ll, state = $rootfn(node, cols, state, t; kwargs...)
                elseif node.type == PhyloPOMP.Node
                    live, ll, state = $singmovefn(0, nchild, node, cols, state, t; kwargs...)
                elseif node.type == PhyloPOMP.Sample
                    live, ll, state = $singmovefn(1, nchild, node, cols, state, t; kwargs...)
                end
            end
            live, ll, state
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_singular_rootfn!(dict) = begin
    demeoccfn = dict[:demeoccfn]
    fname = :singular_root!
    defn = quote
        const $fname = function(node::GuideNode{F,N,D}, cols, state, t; kwargs...) where {F, N, D <: Enum}
            local i, _, p = rcateg(node.present[:,1], true)
            if i > 0
                local q = inv(p)
                plant!(cols, D(i), node.chillins[1])
                local enns = $demeoccfn(state)
                local ells = ell(cols)
                local live = isalive(enns, ells)
                return live, log(q), state
            else
                return false, Prob(-Inf), state
            end
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_singmovefn!(dict) = begin
    @assert haskey(dict,:eventmap) && haskey(dict,:movemap)
    eventmap = pop!(dict,:eventmap)
    movemap = pop!(dict,:movemap)
    sigs = collect(keys(eventmap))
    pieces = map(sigs) do (m,n)
        events = eventmap[(m,n)]
        moves = movemap[(m,n)]
        nevent = length(events)
        expr = if nevent > 1
            quote
                local movefuns = ($(moves...),)
                local alpha = [f(node, cols, state, t; kwargs...)::Prob
                               for f ∈ ($(events...),)]
                local k,_,p = rcateg(alpha, true)
                if k > 0
                    ll, s = movefuns[k](node, cols, state, t; kwargs...)
                    ll -= log(p)
                else
                    ll = Prob(-Inf)
                    s = state
                end
            end
        else
            movefn = only(moves)
            quote
                ll, s = $(movefn)(node, cols, state, t; kwargs...)
            end
        end
        (:(nsample == $m && nchild == $n), expr)
    end
    msg = :("unrecognized node signature (nsample = $nsample, nchild = $nchild): model is incompatible with genealogy.")
    body = switchblock(pieces...,:(error($msg)))
    fname = :singular_move!
    defn = quote
        const $fname = function(
            nsample::Integer, nchild::Integer, node::GuideNode,
            cols::Coloring, state::S, t::Time; kwargs...) where {S <: NamedTuple}
            local live::Bool
            local ll::Prob
            local s::S
            $body
            live = ll > Prob(-Inf)
            live, ll, s
        end
    end
    push!(dict[:decls],defn)
    fname
end

make_init_state!(dict) = begin
    @assert haskey(dict,:init_state) "init_state not specified"
    init_state = eval(pop!(dict,:init_state))
    defn = quote
        const init_state = (
            node=one(Name),
            ll=zero(Prob),
            live=true,
            cols=Coloring(DemeSet),
            state=$init_state,
        )
    end
    push!(dict[:decls],defn)
    nothing
end

make_rinitfn!(dict) = begin
    @assert haskey(dict,:rinit) "rinit not specified"
    rinit = pop!(dict,:rinit)
    push!(dict[:decls],:(const user_rinit = $rinit))
    push!(
        dict[:decls],
        quote
            const rinitfn = function(;kwargs...)
                (
                    node = one(Name),
                    ll = zero(Prob),
                    live = true,
                    cols = Coloring(DemeSet),
                    state = user_rinit(;kwargs...),
                )
            end
        end
    )
    nothing
end

make_logdmeasure!(dict) = begin
    @assert haskey(dict,:logdmeasure) "logdmeasure not specified"
    f = pop!(dict,:logdmeasure)
    defn = :(const user_logdmeas = $f)
    push!(dict[:decls], defn)
    push!(
        dict[:decls],
        quote
            const logdmeasurefn = function(; node, ll, live, cols, state, kwargs...)
                if live
                    ll + user_logdmeas(;state..., kwargs...)
                else
                    Prob(-Inf)
                end
            end
        end
    )
    nothing
end

make_knowledge!(dict) = begin
    @assert haskey(dict,:knowledge) "knowledge not specified"
    know = pop!(dict,:knowledge)
    push!(dict[:decls],:(const knowledge! = $know))
    nothing
end

filter_pomp(
    x::Module,
    g::Guide;
    kwargs...,
) = begin
    pomp(
        ;t0 = timezero(g),
        times = times(g),
        userdata = (guide = g,),
        init_state = x.init_state,
        rinit = x.rinitfn,
        rprocess = onestep(x.rprocessfn),
        logdmeasure = x.logdmeasurefn,
        kwargs...,
    )
end

macro guide(x, g, arg)
    x = __module__.eval(x)
    @assert x isa Module && isdefined(x,:knowledge!) "improper call to @guide"
    m = x.eval(arg)
    k = x.knowledge!
    esc(:(PhyloPOMP.guide($g,$m,$k)))
end

isalive(enns, ells) = begin
    all(enns .≥ ells)
end
