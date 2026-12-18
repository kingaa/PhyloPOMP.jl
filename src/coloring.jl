import Base: getindex, copy

"""
        Coloring(d)

The `Coloring` struct holds information on the local coloring of a
genealogy.  Construct it with the call `Coloring(d)`, where `d` is
a demeset (see [@demes](@ref `@demes`)).
"""
mutable struct Coloring{D <: Enum, N}
    cols::NTuple{N,BitSet}
    Coloring(demeset::Type{D}) where {D <: Enum} = begin
        demes = instances(demeset)
        new{demeset,length(demes)}(
            Tuple(BitSet() for _ ∈ Base.OneTo(length(demes)))
        )
    end
    Coloring(m::Module) = begin
        @assert isdefined(m,:DemeSet) "DemeSet not defined in $m"
        Coloring(m.DemeSet)
    end
    Coloring(y::Coloring{D,N}) where {D,N} = new{D,N}(copy(y.cols))
end

copy(c::NTuple{N,BitSet}) where N = NTuple{N,BitSet}(copy(i) for i in c)

copy(y::Coloring) = Coloring(y)

getindex(y::Coloring, i::Integer) = getindex(y.cols, i)
getindex(y::Coloring, i::AbstractVector{<:Integer}) = getindex.(Ref(y), Int.(i))
getindex(y::Coloring{D}, i::D) where D = getindex(y, Int(i))
getindex(y::Coloring{D}, i::AbstractVector{D}) where D = getindex.(Ref(y), i)

ell(y::Coloring) = length.(y.cols)

ell(y::Coloring{D}, i::D) where D = length(y.cols[Int(i)])

"""
    swap!(y, i, j, b)

Swap the `b`-th lineage of deme `i` in coloring `y` to deme `j`.
"""
swap!(
    y::Coloring{D},
    i::D, j::D,
    b::Integer,
) where D = begin
    lins = collect(y[i])
    @assert 1 ≤ b ≤ length(lins) "bad b: $b ∉ 1, ..., ℓ."
    lin = lins[b]
    delete!(y[i],lin)
    push!(y[j],lin)
    ell(y)
end

"""
    chop!(y, i, b)

Chop lineage `b` from deme `i`.
"""
chop!(
    y::Coloring{D},
    i::D,
    b::Integer,
) where D = begin
    @assert Int(b) ∈ y[i] "lineage $b is not in '$i' deme"
    delete!(y[i],Int(b))
    ell(y)
end

"""
    chop!(y, i, b, j, c)

Chop lineage `b` from deme `i`; add lineage `c` in deme `j`.
"""
chop!(
    y::Coloring{D},
    i::D,
    b::Integer,
    j::D,
    c::Integer,
) where D = begin
    @assert Int(b) ∈ y[i] "lineage $b is not in '$i' deme"
    chop!(y,i,Int(b))
    push!(y[j],Int(c))
    ell(y)
end

"""
    fork!(y, i, b, j, c)

Fork lineage `b` in deme `i` to lineages given in the vector `c` in demes given respectively by the vector `j`.
"""
fork!(
    y::Coloring{D},
    i::D, b::Integer,
    j::Union{NTuple{N,D},Vector{D}},
    c::Union{NTuple{N,I},Vector{I}},
) where {N,D,I<:Integer} = begin
    @assert Int(b) ∈ y[i] "lineage $b is not in '$i' deme"
    delete!(y[i],Int(b))
    for k ∈ eachindex(j)
        push!(y[j[k]],Int(c[k]))
    end
    ell(y)
end

"""
    plant!(y, i, b)

Plant lineage `b` in deme `i` within coloring `y`.
"""
plant!(
    y::Coloring{D},
    i::D,
    b::Integer,
) where D = begin
    push!(y[i],Int(b))
    ell(y)
end
