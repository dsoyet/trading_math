include("E012.jl")
include("../src/principles.jl")
function retry29(g)
    path=joinpath(dest,"E029-strong-$g.csv")
    lines=isfile(path) ? readlines(path) : [first(readlines(joinpath(dest,"E029-$g-D1.csv")))]
    for row in readlines(joinpath(dest,"E029-$g-D1.csv"))[2:end]
        f=split(row,',')
        f[5]=="TIME_LIMIT" || continue
        f[1:4]==["D011-1-2","D1","P010","1"] || continue
        key=join(f[1:4],',')*","
        any(startswith(key),lines) && continue
        now()<deadline || return
        id=f[1]; i=parse(Int,last(split(id,'-')))
        rule=Symbol(f[3]); yes=f[4]=="1"
        r=d011(g,i)
        h=Rules(discrete=true,cap=.5,hold=2,dd=.1)
        function restrict(m,s,e)
            if rule==:P010 && yes
                @constraint(m,[t=1:58,j=1:2],sum(s[t:t+5,j])<=5)
                @constraint(m,[t=1:63,j=1:2],sum(e[max(1,t-1):t,j])<=s[t,j])
                @constraint(m,[t=1:63,j=1:2],s[t,j]<=sum(e[max(1,t-4):t,j]))
                @constraint(m,[t=1:63,j=1:2],sum(e[max(1,t-2):t,j])<=1)
            else
                covering(r[3:66],h,rule,yes)(m,s,e)
            end
        end
        a=human(r,3,h;restriction=restrict,seconds=360.)
        @assert a.lo>0 && observed(r[3:66],a.q,rule)==yes
        ch=replay(r,3,a.q,Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true),-3:3)
        @assert ch.violation<1e-7 && ch.passed==7
        z=features(r,a.q)
        stats=(ch.passed,ch.reports[4].profit,z.turnover,length(z.gains),z.holding,z.winrate,z.payoff)
        atomic(io->write(io,a.q),joinpath(dest,"E029-strong-$id-D1-$rule-$yes.bin"))
        push!(lines,key*join((a.status,a.lo,a.hi,a.gap,a.sec,a.violation,stats...),','))
        savepoint(path,lines)
        println(now()," ",key," ",a.status," ",a.gap)
        flush(stdout)
    end
end
retry29(parse(Int,only(ARGS)))
