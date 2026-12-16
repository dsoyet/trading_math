using Test
include("../experiments/E162.jl")
module Original
include("../experiments/E158.jl")
end
# Literal ordered lots, no fixed-width cost shortcut.
function lot160(q,r)
    prices=Int[]
    p=old=mask=0
    for (i,x) in enumerate(q)
        if x*old<=0
            empty!(prices)
            abs(x)>1 && (mask|=1)
        elseif abs(x)>length(prices)
            gain=sum(sign(x)*(p-f) for f in prices)
            mask|=gain<0 ? 2 : gain>0 ? 4 : 8
        end
        while length(prices)>abs(x)
            popfirst!(prices)
        end
        while length(prices)<abs(x)
            push!(prices,p)
        end
        p+=r[i+1]
        old=x
    end
    mask
end
function direct160(r,n,h,c,K,d,e,m,z)
    best=zeros(Int,9)
    for q in Iterators.product(ntuple(_->-h:h,n)...)
        gain=typemax(Int)
        for lag in 0:d,off in -K:K
            equity,peak,prev=e,m,0
            for i in 1:n+1
                x=i>n || (lag==1 && (i==1 || sign(q[i-1])!=sign(q[i]))) ? 0 : q[i]
                equity-=abs(x-prev)*c
                if 5*equity<4*(z==:P ? peak : 5)
                    gain=-1
                    break
                end
                i<=n && (equity+=x*r[i+off+1])
                peak=max(peak,equity)
                prev=x
            end
            gain=min(gain,equity-e)
        end
        gain<=0 && continue
        f=lot160(q,r)
        for (j,b) in enumerate(bans160)
            f&b==0 && (best[j]=max(best[j],gain))
        end
    end
    best
end
vec160(x)=[x[Symbol(k)] for k in names160]
@testset "Whole construction modes" begin
    R=library160()
    main,start=run160()
    extra=first(run160(true))
    for (name,s) in (("E160",main),("E160-start",start),("E161",extra))
        @test replace(read160(name),"\r"=>"")==s
    end
    data,control,targets=rows160.((main,extra,start))
    @test length(data)==6720 && length(control)==15360 && length(targets)==2688
    @test report160(data,control,targets)==replace(read(joinpath(@__DIR__,"../PHASE4_BUILD_CHARTS.md"),String),"\r"=>"")
    for x in Iterators.flatten((data,control))
        @assert x.U>=x.A>=max(x.B,x.C,x.L,x.G)
        @assert x.B>=x.F && x.C>=max(x.D,x.E)>=min(x.D,x.E)>=x.Z>=x.F
        @assert x.L>=max(x.B,x.D) && x.G>=max(x.B,x.E)
        @assert loss160(x)==(x.L-x.D)-(x.A-x.C)
        @assert x.C-x.B==(x.A-x.B)-(x.A-x.C)
    end
    for (i,r) in enumerate(R)
        p=Original.pair158(r[1:7])
        xs=filter(x->x.id==i && x.n==5 && x.cap==2,data)
        for x in xs
            j=findfirst(==((5,x.equity,x.peak)),Original.states158)
            isnothing(j) && continue
            z=x.model==:P ? 1 : 2
            @test [x.A,x.B,x.L,x.G]==p.v[[1,9,7,8],z,j]
            @test x.C<=p.v[13,z,j]
        end
        for q in Iterators.product(ntuple(_->-2:2,5)...)
            m=mask160(q,r)
            @assert m==lot160(q,r)
            f=Original.flags(q,r)
            @assert (m&2!=0)==(f&32!=0) && (m&4!=0)==(f&64!=0) && (m&14!=0)==(f&128!=0)
        end
    end
    for q in Iterators.product(ntuple(_->-3:3,7)...)
        @assert mask160(q,R[42])==lot160(q,R[42])
    end
    for x in Iterators.flatten((data,control))
        if (x.id in (5,30,42,68,90) && x.n==5 && x.cap==2 && x.equity in (5,32,160)) ||
            (x.id==42 && x.n==7 && x.cap==3 && x.equity==20)
            @test vec160(x)==direct160(R[x.id],x.n,x.cap,x.fee,x.K,x.delay,x.equity,x.peak,x.model)
        end
    end
    anchor=Dict((x.id,x.n,x.cap,x.model,x.equity)=>x for x in data if x.peak==x.equity)
    for t in targets
        for e in (5,10,20,40,160)
            x=anchor[(t.id,t.n,t.cap,t.model,e)]
            @assert t.target==cld(t.percent*x.U,100)
            @assert (vec160(x).>=t.target)==[0<=a<=e-5 for a in vec160(t)]
        end
    end
    full=group160(data,:P,160)
    @test vec160(full[42])==[10,10,10,7,10,5,10,10,5]
    @test vec160(full[30])==[1,1,1,1,1,0,1,1,0]
    @test vec160(full[90])==[16,16,12,9,8,8,16,16,8]
    @test vec160(full[68])==[8,7,4,4,3,3,7,8,3]
    @test all(x->x[1]==x[2],zip(vec160.(full),vec160.(group160(data,:R,160))))
    @test sum(loss160,full)==74 && count(x->x.C==x.D==x.E>x.Z,full)==19
    @test sum(x.C-x.D for x in full if x.A==x.L)==64
    @test direct160([0,1,-2,6,0],3,2,0,0,0,160,160,:P)[1:5]==[18,18,11,9,11]
end
@testset "Replacement and segment choice" begin
    csv=output162(rows160(read160("E160")))
    @test csv==replace(read160("E162"),"\r"=>"")
    full=filter(x->x.model==:P && x.equity==160,rows160(csv))
    sub=filter(x->x.A==x.L && x.C>x.D,full)
    @test (length(sub),count(x->x.direct>x.D,sub),count(x->x.direct>=x.C,sub),count(x->x.direct==x.A,sub))==(37,18,11,4)
    @test sum(x.H-max(x.B,x.C) for x in full)==24
    @test sum(x.A-x.H for x in full)==10
    @test full[42].direct==9 && full[107].direct==22
    @test full[4].H==12 && full[83].H==13
    for (i,q,hybrid,v) in ((4,(1,-2,-1,1,2),true,12),(83,(2,2,-2,-1,-2),false,14),(107,(1,2,2,2,2),true,22))
        r=library160()[i]
        @test adjust162(q,r)[1]==hybrid && profile(q,r,0,1).g==v
    end
end
@testset "Published comparisons" begin
    data,ctrl,hyb,targets=rows160.(read160.(("E160","E161","E162","E160-start")))
    for (z,e,a,b,c,d) in ((:P,5,0,0,0,0),(:R,5,6,3,1,1),(:P,20,19,9,6,3),(:P,160,37,18,11,4))
        sub=filter(x->x.model==z && x.equity==x.peak==e && x.A==x.L && x.C>x.D,hyb)
        @test (length(sub),count(x->x.direct>x.D,sub),count(x->x.direct>=x.C,sub),count(x->x.direct==x.A,sub))==(a,b,c,d)
    end
    free=group160(data,:P,160)
    shifted=filter(x->x.K==1 && x.delay==1,group160(ctrl,:P,160))
    change=loss160.(shifted)-loss160.(free)
    @test (sum(change),change[15],change[21],signs160(change))==(9,1,-1,"28/202/26")
    @test sum(x.C-x.D for x in free)==91 && sum(x.C-x.E for x in free)==614
    @test sum(x.H-max(x.B,x.C) for x in hyb if x.model==:P && x.equity==160)==24
    for z in (:P,:R)
        v=filter(t->t.n==5 && t.cap==2 && t.model==z && t.target>0 && t.percent==100,targets)
        @test [count(x->x[k]<0,v) for k in (:B,:C,:D,:E)]==[55,193,211,232]
        @test sum(t.D-t.C for t in v if t.D>=0)==(z==:P ? 4 : 0)
    end
    @test cash160((1,0,2),[0,11,0,5,0],1,0,0)==(15,1,5)
end
