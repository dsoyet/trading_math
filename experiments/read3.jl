# Include after phase3.jl. Phase 3 files have unquoted, comma-free fields.
function rows3(p)
    ls=readlines(joinpath(phase3,p))
    keys=Tuple(Symbol.(split(first(ls),',')))
    function parse3(s)
        s=="missing" && return missing
        a=tryparse(Int,s)
        isnothing(a) || return a
        x=tryparse(Float64,s)
        isnothing(x) ? String(s) : x
    end
    [NamedTuple{keys}(Tuple(parse3.(split(s,',')))) for s in ls[2:end]]
end
function write3(file,rows)
    function emit(io)
        println(io,join(keys(first(rows)),','))
        for r in rows
            @assert keys(r)==keys(first(rows))
            println(io,join(values(r),','))
        end
    end
    if isdefined(@__MODULE__, :CHECK3)
        io=IOBuffer()
        emit(io)
        expected=readlines(joinpath(phase3,file))
        actual=readlines(IOBuffer(take!(io)))
        if file in ("E050.csv","E051.csv","E056.csv","E057.csv")
            @assert length(actual)==length(expected) && actual[1]==expected[1]
            # Runtime is the only nondeterministic column in these four replays.
            j=only(findall(==("sec"),split(expected[1],',')))
            for i=2:length(expected)
                a,b=split(actual[i],','),split(expected[i],',')
                @assert all(x->isfinite(x) && x>=0,parse.(Float64,(a[j],b[j])))
                @assert deleteat!(a,j)==deleteat!(b,j) (file,i)
            end
        else
            @assert actual==expected file
        end
    else
        atomic(emit,joinpath(phase3,file))
    end
end
function groups3(f,rows)
    d=Dict{Any,Vector{eltype(rows)}}()
    for r in rows
        push!(get!(d,f(r),eltype(rows)[]),r)
    end
    sort(collect(d);by=first)
end
