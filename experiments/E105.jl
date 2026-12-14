include("phase3.jl")
include("read3.jl")
function types105(H,a,b,d,mode,R=0,e=0)
    W=H+4
    [(;l,s,p=(b+(mode==:ideal ? 0 : d*(W-s)+e*max(0,R-s)))//1024) for l=2:H for s=l+1:W if mode==:free || s==l+1]
end
function fast105(H,a,b,d,R=0,e=0)
    T=filter(t->t.s in (t.l+1,R,H+4),types105(H,a,b,d,:free,R,e))
    x=a/32
    f=[log((1-r.p)*x^(1-r.l)+r.p*x^(1+r.l))/r.s for r in T]
    h=[((1-2r.p)*r.l-1)/r.s for r in T]
    t=T[argmax(h)]
    t.s==t.l+1 || return
    neg=findall(<(0),f)
    pos=findall(>(0),f)
    isempty(neg) && return
    best=maximum(h[neg])
    pair=nothing
    for i in neg,j in pos
        y=(h[i]*f[j]-h[j]*f[i])/(f[j]-f[i])
        if y>best+1e-12
            best=y
            pair=(i,j)
        end
    end
    isnothing(pair) && return
    i,j=pair
    r,z=T[i],T[j]
    if r.l>z.l
        r,z=z,r
    end
    r.l<z.l && r.s<z.s && (r.s>r.l+1 || z.s>z.l+1) || return
    slope=(h[j]-h[i])/(f[j]-f[i])
    maximum(h[k]-slope*f[k] for k in eachindex(T) if k!=i && k!=j)<best-1e-10 || return
    (;H,a,b,d,R,e,branch=r.s<z.l+1 ? :runs : :mix,r,z,best,t)
end
function search105()
    found=NamedTuple[]
    for H=5:12,a=34:42,b in (32,64,96,128),d in (4,8,12,16,24)
        x=fast105(H,a,b,d)
        isnothing(x) && continue
        if all(t->t.branch!=x.branch,found)
            println(x)
            push!(found,x)
            length(found)==2 && break
        end
    end
    found
end
const Q105=big(10)^14
function bounds105(r,a)
    t=big(a)//32
    y=(1-r.p)*t^(1-r.l)+r.p*t^(1+r.l)
    function evaluate(mode)
        setrounding(BigFloat,mode) do
            Rational{BigInt}(log(BigFloat(y)))/r.s
        end
    end
    evaluate(RoundDown),evaluate(RoundUp)
end
function prove105(x,mode)
    T=types105(x.H,x.a,x.b,x.d,mode,x.R,x.e)
    h=[big((1-2r.p)*r.l-1)/r.s for r in T]
    pairs=[bounds105(r,x.a) for r in T]
    a=first.(pairs)
    b=last.(pairs)
    @assert all(a.<=b) && all(a.*b.>0)
    neg=findall(<(0),b)
    pos=findall(>(0),a)
    i=j=0
    lo=hi=u=v=gap=big(0)//1
    status="NO_NEGATIVE"
    if !isempty(neg)
        i=argmax(h)
        if b[i]<0
            lo=hi=h[i]
            gap=minimum(h[i]-h[k] for k in eachindex(T) if k!=i)
            @assert gap>0
            status="SINGLE"
        else
            for r in neg,s in pos
                h[s]>h[r] || continue
                L=(h[s]-h[r])/(b[s]-a[r])
                U=(h[s]-h[r])/(a[s]-b[r])
                bottom=h[r]-L*b[r]
                top=h[r]-U*a[r]
                diff=minimum(bottom-h[k]+min(L*a[k],U*a[k]) for k in eachindex(T) if k!=r && k!=s)
                if diff>0
                    i,j=r,s
                    lo,hi=bottom,top
                    u,v=L,U
                    gap=diff
                    status="MIXED"
                    break
                end
            end
            @assert j!=0
        end
    end
    if mode==:free
        @assert status=="MIXED" && Set((T[i],T[j]))==Set((x.r,x.z))
        @assert T[argmax(h)]==x.t && count(==(maximum(h)),h)==1
    end
    l1,s1=i==0 ? (0,0) : (T[i].l,T[i].s)
    l2,s2=j==0 ? (0,0) : (T[j].l,T[j].s)
    down(z)=floor(Int,z*Q105)
    up(z)=ceil(Int,z*Q105)
    (;x.H,x.a,x.b,x.d,x.R,x.e,x.branch,mode,l1,s1,l2,s2,low=down(lo),high=up(hi),
      mullo=down(u),mulhi=up(v),margin=down(gap),raw=maximum(h),status)
end
function run105(id,x)
    setprecision(BigFloat,256) do
        rows=[prove105(x,m) for m in (:free,:immediate,:ideal)]
        foreach(println,rows)
        write3(id*".csv",rows)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run105("E105",only(search105()))
