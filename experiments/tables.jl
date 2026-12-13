include("../src/data.jl")
const phase=joinpath(out,"phase2")
function table(file)
    ls=readlines(joinpath(phase,file))
    names=Tuple(Symbol.(split(ls[1],',')))
    function field(x)
        x=="missing" && return missing
        a=tryparse(Float64,x)
        isnothing(a) ? String(x) : a
    end
    [NamedTuple{names}(Tuple(field.(split(s,',')))) for s in ls[2:end]]
end
function writetable(file,rows)
    atomic(joinpath(phase,file)) do io
        println(io,join(keys(first(rows)),','))
        for r in rows
            @assert keys(r)==keys(first(rows))
            println(io,join(values(r),','))
        end
    end
end
avg(x)=isempty(collect(skipmissing(x))) ? missing : mean(skipmissing(x))
function grouped(f,rows)
    gs=Dict{Any,Vector{Any}}()
    for r in rows
        push!(get!(gs,f(r),Any[]),r)
    end
    sort(collect(gs);by=first)
end
