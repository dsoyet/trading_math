include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketrange.jl")
const levels58=(900,950,990,999,1000)
function d036(i,side)
    seed=3610000+i
    x=randn(Xoshiro(seed),26)
    for j=2:26
        x[j]=.6x[j-1]+.8x[j]
    end
    y=round.(Int,8x)
    y[2:2:end].*=side
    y
end
function run58()
    rows=NamedTuple[]
    for i=1:24,side in (-1,1)
        x=d036(i,side)
        for kind in timings[2:end],goal in (:worst,:avg,:nominal)
            now()<limit3 || return
            E=timing(1,kind)
            B=ticketbook(x,1,E,.5)
            g=ticketints(B,x,1,E,goal)
            unit=goal==:avg ? length(E) : 1
            hist=tickethist(B,g)
            dt=@elapsed z=ticketbounds(B,x,1,g,levels58)
            @assert z.V==maximum(keys(hist))
            if goal!=:nominal
                @assert abs(z.V/unit-ticketsolve(B;expected=goal==:avg).v)<1e-6
            end
            for (j,h) in enumerate(levels58)
                count=z.count[j]
                @assert z.V==0 || count==sum(k for (y,k) in hist if 1000y>=z.V*h)
                words=String[]
                function field(a)
                    d=z.defined[j,a]
                    d==0 && return "missing"
                    function idx(w)
                        w in words || push!(words,w)
                        findfirst(==(w),words)
                    end
                    join((d,z.low[j,a],z.high[j,a],idx(z.lower[j,a]),idx(z.upper[j,a])),':')
                end
                fields=NamedTuple{ticketfeatures}(ntuple(field,length(ticketfeatures)))
                push!(rows,(;i,side,kind,goal,h,sha=hash3(Float64.(x)),unit,V=z.V,allplans=sum(values(hist)),
                    positive=sum((k for (y,k) in hist if y>0);init=0),count,sec=dt,fields...,plans=join(words,';')))
            end
        end
    end
    write3("E058.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run58()
