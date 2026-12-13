include("../src/data.jl")
include("../src/solve.jl")
include("../src/features.jl")
include("../src/cost.jl")
include("../src/account.jl")
include("../src/supplement.jl")
using Dates
const deadline=DateTime(2026,12,14,4,0)
const dest=joinpath(out,"phase2")
const hheader="id,K,variant,scope,status,lo,hi,gap,sec,violation,passed,tv,trades,holding,gross,net,dd0,ddmax,levmax,streakmax,undermax,no3worst,rollingmin,net0,winrate,payoff"
function record!(rows,file,id,k,variant,scope,x,h,shifts;seconds=60.)
    key=join((id,k,variant,scope),',')*","
    any(startswith(key),rows) && return
    now()<deadline || exit()
    retry_ipm=id=="D009-1-10" && k==3 && variant==.02 && scope=="all"
    z=human(x,k,h;shifts,seconds,ipm=retry_ipm)
    stats=if isnothing(z.q)
        ntuple(_->missing,16)
    else
        f=features(x,z.q)
        a=z.check.reports
        (z.check.passed,f.turnover,length(f.gains),f.holding,f.gross,f.directional,a[k+1].dd,
         maximum(r.dd for r in a),maximum(r.lev for r in a),maximum(r.streak for r in a),
         maximum(r.under for r in a),maximum(r.no3error for r in a),minimum(r.minrolling for r in a),
         a[k+1].profit,f.winrate,f.payoff)
    end
    push!(rows,key*join((z.status,z.lo,z.hi,z.gap,z.sec,z.violation,stats...),','))
    savepoint(file,rows)
end
