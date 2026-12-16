include("clock163.jl")
const modes174=(:A,:B,:C,:D,:E,:F,:U,:M,:T,:L,:V)
const accounts174=((:U,200,200),(:R,200,200),(:P,200,200),(:R,400,400),(:P,400,400),
                   (:R,10000,10000),(:P,10000,10000),(:R,200,240),(:P,200,240))
const plans174=[ntuple(i->2mod(div(n,5^(5-i)),5),5) for n in 0:3124]
const target174=80
const bad174=10^8
struct Scene174
    p::Vector{Int}
    code::Int
end
# a and b in quarters of a block. At t=512 the optional second slope begins.
function scene174(y,a=4,b=0,c=a,pulse=0,code=0)
    function price(t)
        u=clamp(256b+min(t,512)*a+max(0,t-512)*c,0,5120)
        j=min(4,u÷1024)
        y[j+1]+fld((y[j+2]-y[j+1])*(u-1024j),1024)+fld(pulse*max(0,256-abs(t-768)),256)
    end
    Scene174([price(t)-price(0) for t in 0:1280],code)
end
const wave174=(0,-6,-14,12,4,32)
function cases174()
    cases=Dict{String,Vector{Scene174}}()
    for (name,y) in (("trend",(0,8,16,24,32,40)),("fast",(0,20,40,60,80,100)),
        ("slow",(0,2,4,6,8,10)),("dip",(0,-16,-6,12,22,32)),("rally",(0,18,30,42,54,66)),
        ("bounce",(0,18,4,24,8,34)),("fail",(0,18,4,-8,-20,-32)),
        ("wrong",(0,-8,-16,-24,-32,-40)),("wave",wave174))
        cases[name]=[scene174(y)]
    end
    cases["fork"]=[cases[k][1] for k in ("bounce","fail","rally")]
    cases["pair"]=[cases[k][1] for k in ("bounce","rally")]
    cases["adverse"]=[cases["dip"][1],scene174((0,-16,-30,-38,-46,-54))]
    cases["late"]=[scene174((0,0,0,u+j,v+j,w+j),4,0,4,0,c) for
        (c,u,v,w) in ((0,20,8,10),(1,16,6,8),(2,-12,0,10),(3,18,4,6)) for j in (0,2)]
    cases["news"]=[scene174((0,-4,-8,u+j,v+j,w+j),4,0,4,0,c) for
        (c,u,v,w) in ((0,16,18,20),(1,18,20,22),(2,-24,-10,10),(3,-20,-8,12)) for j in (0,2)]
    for l in 0:6
        cases["dir$l"]=[scene174((0,8,16,24,32-8u,40-16u)) for u in 0:l]
    end
    cases["direction"]=[cases["trend"][1],cases["wrong"][1]]
    center(v,h)=sort(collect(v),by=x->abs(x-h))
    for k in 0:4,l in 0:2
        cases["grid$(k)$(l)"]=[scene174(wave174,a,b) for b in center(-k:k,0) for a in center(4-l:4+l,4)]
    end
    cases["piece"]=[scene174(wave174,a,0,c) for a in (4,3,5) for c in (4,3,5)]
    cases["same"]=[scene174(wave174,a,0,a) for a in (4,3,5)]
    cases["opposite"]=[scene174(wave174,a,0,8-a) for a in (4,3,5)]
    cases["local"]=[scene174(wave174,4,0,4,v) for v in (0,-12,12)]
    cases["cross"]=[scene174(wave174,a,b,c,v) for (a,c) in ((4,4),(3,5),(5,3)) for b in (0,-1,1) for v in (0,-12,12)]
    cases["invalid"]=[cases["wave"][1],scene174((0,-6,-14,-20,-26,-32))]
    for i in 1:3
        r=long166(i)
        p=[0;cumsum(r)]
        cases["seed$i"]=[Scene174([p[2049+t+b]-p[2049+b] for t in 0:1280],0) for b in (0,-64,64)]
    end
    cases
end
# Observations include every realized mark and the currently reported bin.
function histories174(scenes,update)
    h=zeros(Int,length(scenes),5)
    for i in 1:5
        width=update==0 ? 4 : 2^max(0,2-div(i-1,update))
        groups=Dict{Tuple{Int,Vector{Int},Int},Int}()
        for (j,s) in enumerate(scenes)
            key=(i==1 ? 0 : h[j,i-1],s.p[max(1,1+256*(i-2)):1+256*(i-1)],div(s.code,width))
            h[j,i]=get!(groups,key,length(groups)+1)
        end
    end
    h
end
function caps174(p,i)
    (min(8,2+2div(max(0,-p),4)),min(8,2i))
end
# Masks are ordered as modes174. Gates apply to increases, not existing holdings.
function mask174(q,p)
    price=time=small=mono=speed=restore=true
    cost=0//1
    prior=peak=0
    cut=false
    for i in 1:5
        y=q[i]
        v=i==1 ? 0 : p[i]-p[i-1]
        if y>prior
            cost=(prior*cost+(y-prior)*p[i])/y
            if cut
                restore &= v<0 && y<=peak && !(p[i]<-12 && p[i-1]<-12)
            else
                cp,ct=caps174(p[i],i)
                small &= prior>0 || y<=2
                price &= y<=cp
                time &= y<=ct
            end
        elseif y<prior
            mono=false
            cut=true
            speed &= v>=12 && p[i]>cost
        end
        prior=y
        peak=max(peak,y)
    end
    dual=price && time && small
    closed=all(i->q[i]==q[1] || (q[i]==0 && all(j->q[j]==0,i:5)),1:5)
    limit=all(i->q[i]==(maximum(p[1:i])>=16 ? 0 : q[1]),1:5)
    noadd=true
    seen=false
    for i in 2:5
        seen |= q[i]<q[i-1]
        noadd &= !seen || q[i]<=q[i-1]
    end
    (all(==(q[1]),q),small && price && mono,small && time && mono,dual && mono,
     dual && speed && noadd,dual && speed && restore,true,small && mono,closed,limit,dual && noadd)
end
# Delete intermediate marks only on monotone stretches with no orders.
function turns174(p)
    ntuple(5) do i
        t=256*(i-1)+1
        v=Int[]
        for j in t+1:t+256
            diff=p[j]-p[j-1]
            diff==0 && continue
            if !isempty(v) && sign(v[end])==sign(diff)
                v[end]+=diff
            else
                push!(v,diff)
            end
        end
        v
    end
end
struct Outcome174
    g::Int
    raw::Int
    loss::Int
    dd::Rational{Int}
    exposure::Int
    fee::Int
    capital::Int
end
function result174(q,blocks,a)
    z,e,m=a
    base=e
    g=prior=fees=0
    peak=m
    dd=(m-e)//m
    stats=zero163
    for i in 1:6
        y=i==6 ? 0 : q[i]
        fee=abs(y-prior)
        fees+=fee
        prior=y
        g-=fee
        stats=cat163(stats,one163(-fee))
        dd=max(dd,(peak-base-g)//peak)
        i==6 && break
        for v in blocks[i]
            g+=y*v
            stats=cat163(stats,one163(y*v))
            peak=max(peak,base+g)
            dd=max(dd,(peak-base-g)//peak)
        end
    end
    cap=g>=target174 ? need163(stats,z) : bad174
    Outcome174(good163(stats,a) ? g : -bad174,g,max(0,200-e-stats.a),dd,256sum(q),fees,cap)
end
