include("E012.jl")
include("../src/principles.jl")
function profiles29(g,profile)
    file=joinpath(dest,"E029-$g-$profile.csv")
    rows=isfile(file) ? readlines(file) : ["id,profile,rule,yes,status,lo,hi,gap,seconds,violation,pass,net0,tv,trades,holding,winrate,payoff"]
    k=profile=="D3" ? 0 : 3
    h=if profile=="D1"
        Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true)
    elseif profile=="D2"
        Rules(discrete=true,hold=5,entries=3,active=31)
    else
        @assert profile=="D3"
        Rules(discrete=true,fee=.25)
    end
    for i=1:4
        id="D011-$g-$i"
        r=d011(g,i)
        x=r[4-k:66+k]
        for rule in principles, yes in (true,false)
            now()<deadline || return
            key="$id,$profile,$rule,$(Int(yes)),"
            any(startswith(key),rows) && continue
            a=human(x,k,h;restriction=covering(r[3:66],h,rule,yes),seconds=45.)
            if !isnothing(a.q)
                @assert observed(r[3:66],a.q,rule)==yes
                @assert a.check.passed==2k+1
                f=features(x,a.q)
                stats=(a.check.passed,a.check.reports[k+1].profit,f.turnover,length(f.gains),f.holding,f.winrate,f.payoff)
                atomic(io->write(io,a.q),joinpath(dest,"E029-$id-$profile-$rule-$yes.bin"))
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
profiles29(parse(Int,ARGS[1]),ARGS[2])
