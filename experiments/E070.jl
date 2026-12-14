include("E067.jl")
function proof70(x,q,J,H,weight,lines)
    a=exact67(x,q,J,H)
    @assert a.ok && isempty(a.bad)
    n=length(q)
    w=parse.(BigInt,split(weight,':'))
    S=sum(w)
    @assert length(w)==3 && minimum(w)>=0 && S>0
    d=zeros(BigInt,3,n+1)
    penalty=big(0)
    for line in split(lines,'|';keepempty=false)
        j,l,t,m=parse.(Int,split(line,':'))
        @assert j in J && 1<=l<=t<=n && m>0
        d[j+2,l]+=m
        d[j+2,t+1]-=m
        penalty+=m
    end
    R=BigInt.(Int128.(priceunit67*x))
    hi=penalty*Int128(H*priceunit67)
    for t=1:n
        for j=1:3
            w[j]+=d[j,t]
        end
        hi+=abs(sum(w[j]*R[t+j-1] for j=1:3))
    end
    den=S*priceunit67
    (;lo=a.v/a.den,upper=Float64(hi//den),pass=100big(a.v)*den>=99hi*a.den)
end
function certify70(x,q,J,H)
    n=length(q)
    target=exact67(x,q,J,H)
    m=Model(HiGHS.Optimizer)
    set_silent(m)
    set_attribute(m,"threads",1)
    set_attribute(m,"primal_feasibility_tolerance",1e-9)
    @variable(m,-1<=y[1:n]<=1)
    @variable(m,v)
    c=@constraint(m,[j=-1:1],sum(y[t]*x[t+j+1] for t=1:n)>=v)
    @objective(m,Max,v)
    C=Dict{NTuple{3,Int},ConstraintRef}()
    for it=1:60
        optimize!(m)
        assert_is_solved_and_feasible(m;dual=true)
        z=value.(y)
        if 99objective_value(m)<=100target.v/target.den || it==60
            f(a)=max(0,round(Int,2^36*dual(a)))
            weight=join([f(c[j]) for j=-1:1],':')
            lines=join((join((j,l,t,f(r)),':') for ((j,l,t),r) in sort(collect(C);by=first) if f(r)>0),'|')
            b=proof70(x,q,J,H,weight,lines)
            (b.pass || it==60) && return (;it,weight,lines,b...)
        end
        old=length(C)
        for j in J
            e=peak=0.
            l=1
            for t=1:n
                e+=x[t+j+1]*z[t]
                if e>peak
                    peak=e
                    l=t+1
                elseif peak-e>H+1e-8 && !haskey(C,(j,l,t))
                    C[j,l,t]=@constraint(m,sum(x[h+j+1]*y[h] for h=l:t)>=-H)
                end
            end
        end
        if old==length(C)
            f2(a)=max(0,round(Int,2^36*dual(a)))
            weight=join([f2(c[j]) for j=-1:1],':' )
            lines=join((join((j,l,t,f2(r)), ':') for ((j,l,t),r) in sort(collect(C);by=first) if f2(r)>0),'|')
            b=proof70(x,q,J,H,weight,lines)
            return (;it,weight,lines,b...)
        end
    end
end
function run70(g)
    file=joinpath(phase3,"E070-$g.csv")
    for t in rows3("E067-$g-1.0.csv")
        (;e,i,H)=t
        seen3(file,"$e,$i,$H") && continue
        now()<limit3 || return
        extra=t.lo<t.target
        extra && !(e==39 && i==27 && H==.5) && continue
        q=extra ? solve67(e,i,H,.5).y : parse.(Int,split(t.q,':'))
        n=e==39 ? 4096 : 2048
        x=randn(Xoshiro((e==39 ? 2110000 : 2210000)+i),n+2)
        J=e==39 ? (0:0) : (-1:1)
        sec=@elapsed a=certify70(x,q,J,H)
        checkpoint3(file,(;e,i,H,a...,sec,extra=extra ? join(q,':') : "same"))
        println((e,i,H,a.pass,a.it,a.lo/a.upper))
        flush(stdout)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run70(parse(Int,only(ARGS)))
