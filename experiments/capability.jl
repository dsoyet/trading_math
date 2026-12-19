include("../src/capability.jl")
using .TradingCapability

function demo()
    x=[0,4,-3,2,0]
    h=Rules(fee=0.25)
    plans=[Plan(:single,[0,1,1,1,0]), Plan(:staged,[0,0.5,1,1,0]),
           causal(:wait,x,history->0)]
    levels=[k=>[Shock(:shift,[0=>2,k=>1])] for k in 0:1]
    study(x,h,plans,levels;behavior=p->any(==(0.5),p.q),target=1.0)
end

if abspath(PROGRAM_FILE)==@__FILE__
    result=demo()
    for r in result.reports
        @show r.precision r.reselected
        for f in r.frozen
            @show f.plan.id f.stats
        end
    end
    @show result.boundaries
end
