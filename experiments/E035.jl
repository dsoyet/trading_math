include("E012.jl")
include("../src/principles.jl")
function stops35(g,profile)
    @assert profile in ("D1","D2")
    file=joinpath(dest,"E035-$g-$profile.csv")
    rows=isfile(file) ? readlines(file) : ["id,profile,rule,yes,status,lo,hi,gap,seconds,violation,pass,net0,tv,trades,holding,winrate,payoff"]
    k=3
    h=if profile=="D1"
        Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true)
    else
        Rules(discrete=true,hold=5,entries=3,active=31)
    end
    for i=1:4
        id="D011-$g-$i"
        r=d011(g,i)
        x=r[4-k:66+k]
        scaled=r[3:66].*(profile=="D1" ? 2. : .5)
        for rule in (:P012,), yes in (true,false)
            now()<deadline || return
            key="$id,$profile,$rule,$(Int(yes)),"
            any(startswith(key),rows) && continue
            a=human(x,k,h;restriction=covering(scaled,h,rule,yes),seconds=80.)
            if !isnothing(a.q)
                @assert observed(scaled,a.q,rule)==yes
                @assert a.check.passed==2k+1
                f=features(x,a.q)
                stats=(a.check.passed,a.check.reports[k+1].profit,f.turnover,length(f.gains),f.holding,f.winrate,f.payoff)
                atomic(io->write(io,a.q),joinpath(dest,"E035-$id-$profile-$rule-$yes.bin"))
            else
                stats=ntuple(_->missing,7)
            end
            push!(rows,key*join((a.status,a.lo,a.hi,a.gap,a.sec,a.violation,stats...),','))
            savepoint(file,rows)
            println(now()," ",key," ",a.status," ",a.sec)
            flush(stdout)
        end
    end
end
stops35(parse(Int,ARGS[1]),ARGS[2])
