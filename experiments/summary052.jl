include("phase3.jl")
include("read3.jl")
function audit52(z;x=nothing,c=0.,base=nothing)
    (;i,n,kind,s,seed,U)=z
    @assert z.status=="OPTIMAL" && z.sec>=0
    if x===nothing
        @assert seed==3010000+i
        x=randn(Xoshiro(seed),6146)[1:n+2]
    end
    @assert hash3(x)==z.sha
    y=[(x[t]+x[t+1]+x[t+2])/3 for t=1:n]
    base===nothing && (base=sign.(y))
    q=copy(base)
    for f in split(z.q,'|';keepempty=false)
        t,a=split(f,':')
        q[parse(Int,t)]=parse(Float64,a)
    end
    @assert maximum(abs,q)<=1.
    tokens=split(z.w,'|')
    flux=zeros(3,3,s+1,n)
    for f in tokens[4:end]
        t,d,a,b,p=split(f,':')
        u,v,k,l=parse.(Int,(a,b,d,t))
        @assert u!=v && k<s && 1<=l<=n && parse(Float64,p)>0
        flux[u,v,k+1,l]=parse(Float64,p)
    end
    mass=zeros(3,s+1)
    mass[:,1]=parse.(Float64,tokens[1:3])
    @assert abs(sum(mass)-1)<1e-7 && minimum(mass)>=-1e-8
    mass=max.(mass,0.)
    mass./=sum(mass)
    scores=zeros(3,s+1)
    scores[:,2:end].=Inf
    naive=copy(scores)
    mixed=zeros(n)
    for t=1:n
        post=zeros(3,s+1)
        score=fill(Inf,3,s+1)
        plain=copy(score)
        g=0.
        for d=1:s+1,u=1:3
            remain=mass[u,d]
            for v in (mod1(u+1,3),mod1(u+2,3),u)
                a=flux[u,v,d,t]
                k=d+(u!=v)
                if k>s+1 || (u!=v && (kind=="execute" ? abs(u-v)>1 : t==1 || (kind=="unit" && abs(u-v)>1) || (kind=="middle" && t!=n÷2+1)))
                    @assert a==0
                    continue
                end
                @assert a<=remain+1e-7
                f=u==v ? remain : min(a,remain)
                remain-=f
                post[v,k]+=f
                r=kind=="execute" ? sum(@view x[t+u-1:t+v-1]) : x[t+v-1]
                g+=r*f
                score[v,k]=min(score[v,k],scores[u,d]+q[t]*r)
                plain[v,k]=min(plain[v,k],naive[u,d]+base[t]*r)
            end
        end
        mass,scores,naive=post,score,plain
        mixed[t]=g
    end
    function support(r)
        c==0 && return sum(abs,r)
        u,v=0.,-Inf
        for a in r
            u,v=max(u,v-c),max(v,u-c)+a
        end
        max(u,v-c)
    end
    value(r)=c==0 ? sum(abs,r) : support(r)+support(-r)
    fee(q)=c*sum(abs,diff([0.;q;0.]))
    upper=c==0 ? foldl((acc,x)->acc+abs(x),mixed;init=0.) : value(mixed)
    ref=c==0 ? sum(abs,y) : value((x[1:n]+x[3:end])/2)
    e=maximum(abs.([z.err,z.gap,U-ref,sum(mass)-1,z.lo-minimum(scores)+fee(q),z.naive-minimum(naive)+fee(base),z.hi-upper,z.lo-upper]))
    @assert e<=1e-5 (e,z.i,n,kind,s)
    (;i,n,kind,s,batch=i<=32 ? 1 : 2,loss=U-z.lo,naive=U-z.naive,err=e)
end
function summary52()
    rows=audit52.(vcat([rows3("E052-$g.csv") for g=1:8]...))
    @assert length(rows)==length(Set((r.i,r.n,r.kind,r.s) for r in rows))==1280
    results=NamedTuple[]
    for ((batch,kind,s,n),rs) in groups3(r->(r.batch,r.kind,r.s,r.n),rows)
        @assert length(rs)==32
        loss=[r.loss for r in rs]
        naive=[r.naive for r in rs]
        scale=kind in ("execute","observe") ? cbrt(n*s*s) : 1.
        push!(results,(;batch,kind,s,n,loss=mean(loss),se=std(loss)/sqrt(32),scaled=mean(loss)/scale,
            naive=mean(naive),naiveSE=std(naive)/sqrt(32),err=maximum(r->r.err,rs)))
    end
    results
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary052.csv",summary52())
