include("../src/data.jl")
# All gains in half-points. f is roundtrip cost in half-points.
function score(x,q,f)
    i=1
    gains=Int[]
    while i<=length(x)
        if q[i]==0
            i+=1
            continue
        end
        j=i
        z=-f
        while j<=length(x) && q[j]==q[i]
            z+=2q[j]*x[j]
            j+=1
        end
        push!(gains,z)
        i=j
    end
    p=sort(filter(>(0),gains);rev=true)
    m=length(p)
    top=m==0 ? 0 : sum(p[1:cld(m,5)])
    (sum(gains),m,m>=5 && 5top>=4sum(p),top,sum(p))
end
function constrained(x,f)
    n=length(x)
    lim=2sum(abs,x)÷5
    states=[Dict{NTuple{4,Int},Tuple{Int,Int}}() for _=0:n]
    states[1][(0,0,0,0)]=(0,0)
    function keep!(t,key,A,code)
        prev=get(states[t+1],key,(-1,0))
        A>prev[1] && (states[t+1][key]=(A,code))
    end
    for s=0:n-1
        for ((last,w,a,B),(A,code)) in states[s+1]
            keep!(s+1,(0,w,a,B),A,code)
            for d in (-1,1)
                d==last && continue
                z=-f
                word=code
                for t=s+1:n
                    z+=2d*x[t]
                    word+=(d==1 ? 1 : 2)*3^(t-1)
                    z>0 || continue
                    B+z<=lim && keep!(t,(d,w+1,a,B+z),A,word)
                    a<cld(w+1+n-t,5) && keep!(t,(d,w+1,a+1,B),A+z,word)
                end
            end
        end
    end
    best=-1
    winner=0
    for ((_,w,a,B),(A,code)) in states[end]
        if w>=5 && a<=cld(w,5) && A>=4B && A+B>best
            best=A+B
            winner=code
        end
    end
    q=[(0,1,-1)[1+winner÷3^(t-1)%3] for t=1:n]
    value,w,yes,top,total=score(x,q,f)
    @assert best<0 || (yes && value==best)
    (;best,q,w,top,total)
end
function main()
    for i=1:10, f=0:1
        x=rand(Xoshiro(1420000+i),[-3,-2,-1,1,2,3],8)
        best=-1
        for q in Iterators.product(ntuple(_->-1:1,8)...)
            v,w,yes,_,_=score(x,q,f)
            yes && (best=max(best,v))
        end
        @assert constrained(x,f).best==best
    end
    file=joinpath(out,"phase2","E020.csv")
    rows=isfile(file) ? readlines(file) : ["i,seed,c,path,base,winners,share,already,status,lo,hi,gap,seconds,q,newW,newshare"]
    for i=1:64, f=0:1
        seed=1410000+i
        x=rand(Xoshiro(seed),[-4,-3,-2,-1,1,2,3,4],21)
        key="$i,$seed,$(f/4),"
        any(startswith(key),rows) && continue
        v,W,yes,top,total=score(x,sign.(x),f)
        t=@timed constrained(x,f)
        a=t.value
        @assert a.best<=v && (!yes || a.best==v)
        scoreval=a.best<0 ? -Inf : a.best/2
        status=a.best<0 ? "INFEASIBLE" : "EXACT_DP"
        push!(rows,key*join((join(x,":"),v/2,W,top/total,Int(yes),status,scoreval,scoreval,0,t.time,
                 join(a.q,":"),a.w,a.total>0 ? a.top/a.total : missing),','))
        atomic(io->foreach(s->println(io,s),rows),file)
    end
end
main()
