include("clock163.jl")
const configs163=[(h,c) for h in modes163 for c in (2,4,6) if c==4 || h in (:C,:D,:E,:F,:Z)]
const allowedtags163=[[t+1 for t in 0:71 if allowed163(h,c,t)] for (h,c) in configs163]
const NA163=10^8
@inline rank163(x)=(x.g,x.a,x.b)
# Cash minima and robust optimal values, grouped by nominal tag.
function select163(book,s,fixedtarget)
    u=maximum(x->x.g,s)
    best=ones(Int,72,length(accounts163))
    limits=fill(NA163,72,2,2)
    for j in eachindex(s)
        x=s[j]
        x.g<0 && continue
        t=1+book.tags[j]
        @inbounds for a in eachindex(accounts163)
            if rank163(x)>rank163(s[best[t,a]]) && good163(x,accounts163[a])
                best[t,a]=j
            end
        end
        for (h,goal) in enumerate((fixedtarget,cld(95u,100)))
            x.g<goal && continue
            limits[t,h,1]=min(limits[t,h,1],need163(x,:P))
            limits[t,h,2]=min(limits[t,h,2],need163(x,:R))
        end
    end
    ids=ones(Int,length(configs163),length(accounts163))
    starts=fill(NA163,length(configs163),2,2)
    for (i,tags) in enumerate(allowedtags163)
        for a in eachindex(accounts163)
            j=1
            for t in tags
                w=best[t,a]
                (rank163(s[w]),-w)>(rank163(s[j]),-j) && (j=w)
            end
            ids[i,a]=j
        end
        for h in 1:2,z in 1:2
            starts[i,h,z]=minimum(limits[t,h,z] for t in tags)
        end
    end
    ids,starts
end
include("underwater163.jl")
# For solvent plans, max DD over any ordered peak and trough. Independent
# blocks before this peak contribute their minimum terminal balance.
@inline function tick163(y,m,w)
    m=max(m,y)
    (m-y)*w[2]>w[1]*m && (w=(m-y,m))
    m,w
end
function actual163(r,book,id,kind,k,account,p,bands)
    _,e,M=account
    e+p.a<0 && kind!=:joint && return underwater163(r,book,id,kind,k,account,bands)
    w=e+p.a<0 ? (1,1) : (M-e-p.a,M)
    id==1 && return w
    q=book.plans[id]
    if kind==:joint
        origin=(length(r)-1280)÷2
        for d in -k:k
            y=e
            m=M
            for j in q
                j==1 && break
                t,u,x,z=book.arcs[j]
                y-=abs(z-x)
                m,w=tick163(y,m,w)
                z==0 && continue
                @inbounds for i in origin+1+128t+d:origin+128u+d
                    y+=z*r[i]
                    m,w=tick163(y,m,w)
                end
            end
        end
    else
        for side in (kind==:mix ? (1,2) : (0,))
            offsets(j)=kind in (:ind,:mix,kind163(book.arcs[j])) ?
                ((side==2 ? 0 : -k):(side==1 ? 0 : k)) : (0:0)
            # Compute worst future floor excluding the current block.
            tail=zeros(Int,4)
            locals=fill(zero163,4)
            future=zero163
            for l in 4:-1:1
                j=q[l]
                j==1 && continue
                tail[l]=future.a
                block=inf163
                for d in offsets(j)
                    block=worst163(block,bands[d+65,j])
                end
                locals[l]=block
                future=cat163(block,future)
            end
            base=e
            for l in 1:4
                j=q[l]
                j==1 && break
                t,u,x,z=book.arcs[j]
                for d in offsets(j)
                    y=m=base
                    at=256+128t+d
                    @inbounds for i in 257+128t-64:at
                        y+=x*r[i]
                        m,w=tick163(y,m,w)
                    end
                    y-=abs(z-x)
                    m,w=tick163(y,m,w)
                    if z!=0
                        @inbounds for i in at+1:256+128u-64
                            y+=z*r[i]
                            m,w=tick163(y,m,w)
                        end
                    end
                    _,w=tick163(y+tail[l],m,w)
                end
                base+=locals[l].g
            end
        end
    end
    w
end
function medianhold163(book,id)
    lens=Int[]
    start=0
    for j in book.plans[id]
        j==1 && break
        t,_,x,y=book.arcs[j]
        x==0 && (start=t)
        y==0 && push!(lens,128*(t-start))
    end
    isempty(lens) ? 0 : sum(lens)÷length(lens) # <=2 episodes
end
# T1/T6: mixture of shifts, full clock, with transaction fees.
function upper163(r,n,kind,k)
    h=kind in (:joint,:mix,:ind) ? k : 0
    den=2h+1
    origin=(length(r)-1280)÷2
    prefix=[0;cumsum(r)]
    a=0
    b=c=-den
    for t in 1:128n
        g=prefix[origin+1+t+h]-prefix[origin+t-h]
        a,b,c=max(a,b-den,c-den),max(b,a-den,c-2den)+g,max(c,a-den,b-2den)-g
    end
    fld(8max(a,b-den,c-den),den)
end
const head163="path,n,step,kind,K,account,e,m,mode,cap,U,target,now,plan,hold,ddN,ddD,loss,base,baseplan,basehold,frozen,safe,fddN,fddD,floss,xHalf,x95,upper"
function study163(i,n=10,step=2;main=true)
    r=path163(i)
    book=book163(r,n,step)
    bands=bands163(r,book)
    baseline=zeros(Int,length(configs163),length(accounts163))
    vbase=similar(baseline)
    target=0
    io=IOBuffer()
    function collect163(kind,k,s)
        if k==0 && kind==:joint
            target=cld(maximum(x->x.g,s),2)
        end
        !main && (!(kind in (:ind,:joint,:mix)) || !(k in (0,4,16,64))) && return
        ids,starts=select163(book,s,target)
        if k==0 && kind==:joint
            baseline.=ids
            vbase.=map(j->s[j].g,ids)
        end
        upper=upper163(r,n,kind,k)
        @assert upper>=s[ids[1,1]].g
        cache=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
        function draw(j,a)
            get!(cache,(j,a)) do
                actual163(r,book,j,kind,k,accounts163[a],s[j],bands)
            end
        end
        for (a,(z,e,m)) in enumerate(accounts163),(l,(mode,cap)) in enumerate(configs163)
            !main && a ∉ (1,2,6) && continue

            j=ids[l,a]
            f=baseline[l,a]
            p=s[j]
            pf=s[f]
            dd=draw(j,a)
            fd=draw(f,a)
            safe=good163(pf,accounts163[a])
            @assert z!=:P || (5dd[1]<=dd[2] && safe==(5fd[1]<=fd[2]))
            loss(x)=max(0,(z==:U ? e : 200)-e-x.a)
            start(h)=z==:U ? -2 : (v=starts[l,h,z==:P ? 1 : 2]; v==NA163 ? -1 : v)
            println(io,join((i,n,step,kind,k,z,e,m,mode,cap,s[ids[1,1]].g,target,p.g,j,
                medianhold163(book,j),dd...,loss(p),vbase[l,a],f,medianhold163(book,f),pf.g,
                Int(safe),fd...,loss(pf),start(1),start(2),upper),","))
        end
    end
    each163(collect163,r,book,main ? 256 : 64)
    if main
        r=long166(i)
        total=fill(inf163,length(book.plans))
        lo=0
        for k in (512,1024,2048)
            joint163!(total,r,book,lo,k,2048)
            collect163(:joint,k,total)
            lo=k+1
        end
    end
    String(take!(io))
end
function batch163(extra=false)
    jobs=extra ? vcat([(i,5,2) for i in 1:24],[(i,10,1) for i in 1:3]) : [(i,10,2) for i in 1:24]
    body=Vector{String}(undef,length(jobs))
    Threads.@threads for i in eachindex(jobs)
        body[i]=study163(jobs[i]...;main=!extra)
    end
    head163*"\n"*join(body)
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (extra,file) in ((false,"E163.csv"),(true,"E165.csv"))
        write(joinpath(@__DIR__,"../results",file),batch163(extra))
    end
end
