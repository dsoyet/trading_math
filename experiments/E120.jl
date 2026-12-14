include("E119.jl")
function envelope120(x,p,kind,pct)
    n=58
    beta,unit,B=pct==0 ? (1,1,5) : (9,10,0)
    Y=zeros(Int,n)
    X=zeros(Int,n)
    U=zeros(Int,n)
    risk=fill(typemax(Int),n,n)
    lev=fill(typemax(Int),n)
    L=1
    X[1]=U[1]=50
    # Each independent block includes the idle time up to its own entry.
    for block=1:length(p)+1
        last=block>length(p)
        R=last ? n : 3+3*(p[block][2]+2)
        Z=Matrix{Int}[]
        for (a,b) in (last ? [(0,0)] : timing(1,kind))
            tmp=zeros(Int,2,R-L+1)
            if !last
                start,stop,s=p[block]
                i=4+3*(start+a+1)
                j=3+3*(stop+b+1)
                startprice=sum(@view x[1:start+a+1])
                for t=i:j
                    level=sum(@view x[1:(t-2)÷3])
                    tmp[1,t-L+1]=2s*(level-startprice)-(t==j ? 2 : 1)
                    tmp[2,t-L+1]=t==j ? 0 : 1
                end
                tmp[1,j-L+2:end].=tmp[1,j-L+1]
            end
            push!(Z,tmp)
        end
        for t=L:R
            ti=t-L+1
            X[t]=X[L]+minimum(z[1,ti] for z in Z)
            U[t]=U[L]+maximum(z[1,ti] for z in Z)
            lev[t]=min(lev[t],X[L]+minimum(z[1,ti]-47z[2,ti] for z in Z))
            for s=L:t
                si=s-L+1
                risk[s,t]=B+(unit-beta)*X[L]+minimum(unit*z[1,ti]-beta*z[1,si] for z in Z)
            end
        end
        for s=L:R
            Y[s]=B+unit*X[R]-risk[s,R]
        end
        L=R
    end
    flat=copy(lev)
    for t=1:n,s=1:t
        if risk[s,t]==typemax(Int)
            risk[s,t]=B+unit*X[t]-Y[s]
        end
        push!(flat,risk[s,t])
    end
    low=minimum(B .+ unit*X .- beta*accumulate(max,X))
    high=minimum(B .+ unit*X .- beta*accumulate(max,U))
    truth=minimum(risk)
    @assert high<=truth<=low
    (;flat,X,lev,endings=vec(minimum(risk;dims=1)),falsepass=low>=0>truth,falsereject=truth>=0>high)
end
function rule120(g,x)
    (;g,x,bad=findall(<(0),x))
end
function best120(zs)
    best=0//1
    for a in zs
        a.g<=best && continue
        for b in zs
            b.g>a.g && continue
            t=interval119(a.x,b.x,a.bad,b.bad)
            isnothing(t) && continue
            best=max(best,b.g+(a.g-b.g)*t[2])
        end
    end
    best
end
function case120(r)
    kind=Symbol(r.kind)
    x=d050(r.i,r.side)
    plans=plans119(kind)
    a=b=0
    maps=[NamedTuple[] for _=1:3]
    for p in plans
        y=envelope120(x,p,kind,r.pct)
        u=constraints119(paths119(x,p,kind),r.pct)
        @assert u.m==y.flat && u.gain==last(y.X)-50
        a+=y.falsepass
        b+=y.falsereject
        push!(maps[1],rule120(u.gain,[y.lev;u.u[2]]))
        push!(maps[2],rule120(u.gain,[u.u[1];u.m[59:end]]))
        push!(maps[3],rule120(u.gain,[y.lev;y.endings]))
    end
    L,D,T=best120.(maps)
    parseval(s)=//(parse.(Int,split(s,"//"))...)
    coarse=parseval(r.coarse)
    full=parseval(r.full)
    @assert coarse<=L<=T<=full && coarse<=D<=full
    (;r.i,r.side,r.kind,r.pct,coarse,L,D,T,full,plans=length(plans),falsepass=a,falsereject=b,status="EXACT")
end
function run120(;audit=false)
    path=joinpath(phase3,"E120.csv")
    rows=NamedTuple[]
    for ((i,side,kind),a) in groups3(r->(r.i,r.side,r.kind),rows3("E119.csv"))
        !audit && now()>=limit3 && return
        !audit && seen3(path,"$i,$side,$kind,1") && continue
        part=case120.(a)
        if audit
            append!(rows,part)
        else
            atomic(path) do io
                isfile(path) ? write(io,read(path)) : println(io,join(keys(first(part)),','))
                for r in part
                    println(io,join(values(r),','))
                end
            end
        end
        if side==1 && kind=="joint" && i%8==0
            println(i)
            flush(stdout)
        end
    end
    audit && write3("E120.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run120()
