include("E012.jl")
include("../src/principles.jl")
function activeexit(x,h,B,active)
    function impose(m,s,e)
        n=length(x)
        flags=VariableRef[]
        for a=1:n-1,j=1:2
            k=findfirst(<=(-B),cumsum((3-2j)*h.cap.*x[a:end]))
            isnothing(k) && continue
            b=a+k-1
            b==n && continue
            miss=1-e[a,j]+sum((1-s[t,j] for t=a+1:b);init=0)
            if active
                @constraint(m,miss>=s[b+1,j])
                y=@variable(m,binary=true)
                @constraint(m,y<=e[a,j])
                @constraint(m,miss<=(b-a+1)*(1-y))
                push!(flags,y)
            else
                @constraint(m,miss>=1)
            end
        end
        active && @constraint(m,sum(flags)>=1)
        @constraint(m,[t=1:n,j=1:2],sum(e[max(1,t-h.hold+1):t,j])<=s[t,j])
    end
end
function verifyexit(x,q,B)
    pnl=0.
    hits=0
    for i=1:length(q)-1
        (i==1 || q[i]*q[i-1]<=0) && (pnl=0.)
        pnl+=q[i]*x[i]
        if pnl<=-B
            q[i]*q[i+1]>0 && return -1
            hits+=1
        end
    end
    hits
end
function main38(g,d)
    path=joinpath(dest,"E038-$g-$d.csv")
    lines=isfile(path) ? readlines(path) : ["id,profile,B,active,status,lo,hi,gap,seconds,violation,hits"]
    h=d=="D1" ? Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true) :
         Rules(discrete=true,hold=5,entries=3,active=31)
    for i=1:4, b in (1.5,3.)
        id="D011-$g-$i"
        B=b*h.cap
        r=d011(g,i)
        x=r[4:66]
        # The yes-side optimum already attains one of the two partitions.
        ex=B==1.5 ? "E029" : "E035"
        prev=read!(joinpath(dest,"$ex-$id-$d-P012-true.bin"),zeros(63))
        old=verifyexit(x,prev,B)
        @assert old>=0
        active=old==0
        key="$id,$d,$B,$(Int(active)),"
        any(startswith(key),lines) && continue
        now()<deadline || return
        a=human(r,3,h;restriction=activeexit(x,h,B,active),seconds=60.)
        hits=missing
        if !isnothing(a.q)
            hits=verifyexit(x,a.q,B)
            @assert hits>=0 && (hits>0)==active && a.check.passed==7
            atomic(io->write(io,a.q),joinpath(dest,"E038-$id-$d-$B.bin"))
        end
        push!(lines,key*join((a.status,a.lo,a.hi,a.gap,a.sec,a.violation,hits),','))
        savepoint(path,lines)
        println(now()," ",last(lines))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main38(parse(Int,ARGS[1]),ARGS[2])
