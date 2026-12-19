isdefined(@__MODULE__,:Ticket201) || include("E201.jl")
function add208(io,name,os)
    rs=[ticks201(o,false) for o in os]
    for side in (:L,:R),clock in (:short,:equal),rule in (:one,:two,:up,:down)
        plans=[plan201(o,side,clock,rule) for o in os]
        for mode in (:joint,:late,:ind),k in (0,1,3,5)
            a=stats201(os,plans,rs,shifts201(mode,k),mode)
            row201(io,name,side,clock,rule,mode,k,a[1:10]...,a[11],a[13],a[16],a[18],a[20],a[22],a[23])
        end
    end
end
function head208()
    io=IOBuffer()
    println(io,"group,side,clock,rule,mode,K,N,entered,scenes,winIn,hitIn,meanIn,winAll,hitAll,meanAll,payoff,worstSharedIn,avgWorstIn,maxDD,solidIn,secureIn,rateIn,rateAll")
    io
end
function more208()
    io=head208()
    for family in 1:6
        rows=Ticket201[]
        for id in 1:100
            append!(rows,tickets201(id,sample(@sprintf("D%03d-%03d",family,id)),10000,1000))
        end
        add208(io,"F$family",rows)
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(out,"E208.csv"),more208())
end
