using Test
include("../experiments/E190.jl")
include("../experiments/clock163.jl")

# Independent small tree: explicitly form attainable success sets, in contract units.
function sets187(k,right,once,path="",q=0,v=0,closed=false)
    if length(path)==4
        return Set([v>=24 ? 1<<parse(Int,path;base=2) : 0])
    end
    waiting=right && q==0 && !closed && !occursin("11",path)
    menu=closed || waiting ? (0:0) : q==0 ? (2:2:8) : (0:2:(once ? q : 8))
    out=Set{Int}()
    for a in menu
        kids=Set{Int}[]
        for s in (-1,1)
            worst=typemax(Int)
            ok=true
            for delay in 0:k
                tape=[fill(q*s,delay);-abs(a-q);fill(a*s,4-delay)]
                cash=foldl(cat163,one163.(tape);init=zero163)
                # v is already net of prior liquidation reserve.
                ok &= good163(cash,(:R,200+v+q,200))
                net=v+q+cash.g-a
                ok &= net-(length(path)<3 ? k*a : 0)>=-40
                worst=min(worst,net)
            end
            push!(kids,ok ? sets187(k,right,once,path*(s==1 ? "1" : "0"),a,worst,closed || (q>0 && a==0)) : Set{Int}())
        end
        for x in kids[1], y in kids[2]
            push!(out,x|y)
        end
    end
    out
end

@testset "Entry187" begin
    tables=(files187()...,extra187()...)
    names=("E187.csv","E188.csv","E189.csv","E190.csv","E191.csv")
    for (name,data) in zip(names,tables)
        @test read(joinpath(@__DIR__,"../results",name),String)==data
    end
    for k in 0:1, r in (false,true), once in (false,true)
        masks=sets187(k,r,once)
        for fair in (false,true)
            score(x)=sum(weight187(4,n,0,fair)*isodd(x>>n) for n in 0:15)
            @test maximum(score,masks)==solve187(Tree187(4,k,r,once ? :once : :free,9,fair,24))[1]
        end
    end
    for row in split(chomp(tables[1]),'\n')[2:end]
        a=split(row,',')
        den,hit,frozen,breach,cap,oracle=parse.(Int,a[7:end])
        @test 0<=hit<=oracle<=den
        @test frozen+breach<=den && 0<=cap<=den
        a[3]=="1" && @test (hit,0)==(frozen,breach)
    end
    paths=[split(x,',') for x in split(chomp(tables[2]),'\n')[2:end]]
    @test [sum(parse(Int,x[3])*parse(Int,x[j]) for x in paths) for j in 6:7]==[9208,6100]
    @test fifo187((4,8,12,0),3,2,0)==(8,12,0,0)
    for row in split(chomp(tables[5]),'\n')[2:end]
        a=split(row,',')
        truebest=solve187(Tree187(parse(Int,a[1]),parse(Int,a[2]),a[3]=="R",Symbol(a[4]),9,false,24))[1]
        @test parse(Int,a[end-2])<=parse(Int,a[end])<=parse(Int,a[end-1])<=truebest
        a[5]=="base" && @test parse(Int,a[end])==truebest
    end
end
