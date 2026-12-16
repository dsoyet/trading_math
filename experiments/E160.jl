include("E154.jl")
# bits: large opening, add at a loss, add at a gain, add at break-even
const names160=("A","B","C","D","E","F","L","G","Z")
const bans160=(0,14,1,3,5,15,2,4,7)
const states160=((5,5),(10,10),(20,20),(40,40),(36,40),(32,40),(160,160),(5,40))
const cuts160=(100,99,95)
function library160()
    rng=Xoshiro(4165)
    [vcat(r,rand(rng,-5:5,2)) for r in artificial()]
end
function mask160(q,r)
    # oldest to newest fill prices, capacity three
    f1=f2=f3=prev=price=m=0
    for i in eachindex(q)
        x=q[i]
        n=abs(x)
        h=abs(prev)
        if x*prev<=0
            n>1 && (m|=1)
            f1=f2=f3=price
        elseif n>h
            pnl=sign(x)*(h*price-f1-(h==2 ? f2 : 0))
            m|=pnl<0 ? 2 : pnl>0 ? 4 : 8
            h==1 && (f2=price)
            f3=price
        elseif n<h
            f1,f2=h-n==2 ? (f3,f3) : (f2,f3)
        end
        price+=r[i+1]
        prev=x
    end
    m
end
function cash160(q,r,c,K,delay)
    a=b=0
    g=typemax(Int)
    for d in 0:delay,k in -K:K
        y=m=prev=0
        for i in eachindex(q)
            x=d==1 && (i==1 || q[i]*q[i-1]<=0) ? 0 : q[i]
            if c>0
                y-=c*abs(x-prev)
                a=max(a,-y)
                b=max(b,4m-5y)
            end
            y+=x*r[i+1+k]
            m=max(y,m)
            a=max(a,-y)
            b=max(b,4m-5y)
            prev=x
        end
        y-=c*abs(prev)
        a=max(a,-y)
        b=max(b,4m-5y)
        g=min(g,y)
    end
    g,a,b
end
function cells160(r,::Val{N},cap,c=0,K=1,delay=0) where N
    @assert cap in 2:3 && length(r)>=N+2 && K in 0:1 && delay in 0:1 && c in 0:1
    # Per exact gain and violation set, minimum equity for fresh peak,
    # old peak 40, and principal respectively.
    cells=fill(typemax(Int),3,16,5*N*cap+1)
    for q in Iterators.product(ntuple(_->-cap:cap,N)...)
        g,a,b=cash160(q,r,c,K,delay)
        g>0 || continue
        j=mask160(q,r)+1
        cells[1,j,g+1]=min(cells[1,j,g+1],b)
        cells[2,j,g+1]=min(cells[2,j,g+1],max(32+a,b))
        cells[3,j,g+1]=min(cells[3,j,g+1],4+a)
    end
    # Subset minimum across admissible violation sets.
    for bit in (1,2,4,8),j in 0:15
        j&bit==0 && continue
        for g in axes(cells,3),k in 1:3
            cells[k,j+1,g]=min(cells[k,j+1,g],cells[k,j-bit+1,g])
        end
    end
    cells[:,:,1].=0
    cells
end
function value160(cells,ban,k,e)
    for g in reverse(axes(cells,3))
        cells[k,16-ban,g]<=e && return g-1
    end
    error("empty plan missing")
end
function required160(cells,ban,k,u)
    n=minimum(@view cells[k,16-ban,u+1:end])
    n==typemax(Int) ? -1 : max(0,n-5)
end
function run160(extra=false)
    out=IOBuffer()
    start=IOBuffer()
    println(out,"id,n,cap,fee,K,delay,model,equity,peak,U,",join(names160,","))
    println(start,"id,n,cap,model,percent,target,",join(names160,","))
    for (id,r) in enumerate(library160())
        designs=extra ? ((5,2,1,1,0),(5,2,0,0,0),(5,2,0,0,1),(5,2,0,1,1)) :
            id<=64 ? ((5,2,0,1,0),(5,3,0,1,0),(7,2,0,1,0),(7,3,0,1,0)) : ((5,2,0,1,0),)
        for spec in designs
            n,h,c,K,d=spec
            cells=cells160(r,Val(n),h,c,K,d)
            U=value160(cells,0,1,typemax(Int)-1)
            for z in ("P","R")
                for (e,m) in states160
                    z=="P" && 5e<4m && continue
                    k=z=="R" ? 3 : e==m ? 1 : 2
                    vals=map(b->value160(cells,b,k,e),bans160)
                    println(out,join((id,spec...,z,e,m,U,vals...),","))
                end
                extra && continue
                for t in cuts160
                    u=cld(t*U,100)
                    need=map(b->required160(cells,b,z=="P" ? 1 : 3,u),bans160)
                    println(start,join((id,n,h,z,t,u,need...),","))
                end
            end
        end
    end
    String(take!(out)),String(take!(start))
end
if abspath(PROGRAM_FILE)==@__FILE__
    dir=joinpath(@__DIR__,"../results")
    a,b=run160()
    write(joinpath(dir,"E160.csv"),a)
    write(joinpath(dir,"E160-start.csv"),b)
    write(joinpath(dir,"E161.csv"),first(run160(true)))
end
