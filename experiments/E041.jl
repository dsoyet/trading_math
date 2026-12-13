include("E012.jl")
include("../src/principles.jl")
function compare41(g)
    file=joinpath(dest,"E041-$g.csv")
    rows=isfile(file) ? readlines(file) : ["id,C,initial,policy,status,lo,hi,gap,seconds,violation,maxDD,maxLev,holding,longest,trades,turnover,active"]
    for i=1:4,C in (100.,25.,12.5), name in ("base","short","long")
        now()<deadline || return
        id="D011-$g-$i"
        key="$id,$C,$(100/C),$name,"
        any(startswith(key),rows) && continue
        h=Rules(discrete=true,dd=.1,capital=C)
        x=d011(g,i)[3:67]
        function restrict(m,s,e)
            if name=="short"
                @constraint(m,[t=1:58,j=1:2],sum(s[t:t+5,j])<=5)
                @constraint(m,[t=1:63,j=1:2],s[t,j]<=sum(e[max(1,t-4):t,j]))
            elseif name=="long"
                covering(x[1:64],h,:P010,false)(m,s,e)
            end
        end
        a=human(x,1,h;restriction=restrict,seconds=60.)
        if !isnothing(a.q)
            q=a.q
            @assert a.check.passed==3
            long=max(longest(q.>0),longest(q.<0))
            @assert name=="base" || (name=="short")==observed(x[1:64],q,:P010)==(long<=5)
            z=features(x,q)
            stats=(maximum(t.dd for t in a.check.reports),maximum(t.lev for t in a.check.reports),z.holding,long,
                length(z.gains),turn(q),count(!iszero,q))
            atomic(io->write(io,q),joinpath(dest,"E041-$id-$C-$name.bin"))
        else
            stats=ntuple(_->missing,7)
        end
        push!(rows,key*join((a.status,a.lo,a.hi,a.gap,a.sec,a.violation,stats...),','))
        savepoint(file,rows)
        println(now()," ",key," ",a.status," ",a.sec)
        flush(stdout)
    end
end
compare41(parse(Int,only(ARGS)))
