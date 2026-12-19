using Test
include("../experiments/capability.jl")
include("../experiments/E201.jl")

@testset "Execution and probability" begin
    h=Rules(fee=0.5,capital=10,dd=0.2)
    x=[0,4,-2,0,0]
    p=Plan(:one,[0,1,0,0,0])
    s=simulate(x,h,p,[Shock(:shift,[0=>3,1=>1])];target=3).stats
    @test (s.expected,s.worst,s.win,s.hit,s.payoff,s.risk)==(1.5,-3.,.75,.75,1.,.25)
    @test s.maxdd≈.3 && s.worst_rows==[2]
    empty=simulate(x,h,p,[Shock(:size,[2=>1])]).stats
    @test ismissing(empty.expected) && empty.rejected==1 && isempty(empty.worst_rows)
    @test (s.turnover,s.frequency,s.holding)==(2,.2,1)
    a=simulate(x,h,p,[Shock(:entry,[1=>1,0=>1])])
    @test a.stats.rejected==.5 && a.stats.expected==3 && :collision in a.rows[1].errors
    bad(k,v)=only(simulate(x,h,p,[Shock(k,[v=>1])]).rows)
    @test :outside in bad(:shift,-2).errors
    @test :order in bad(:exit,-2).errors
    @test :position in bad(:size,2).errors
    @test bad(:flip,true).profit==-5
    @test bad(:omit_trade,true).profit==0
    @test :hold in only(simulate(x,Rules(discrete=true,hold=2),p).rows).errors
    @test only(simulate(x,h,Plan(:reverse,[1,-1,0,0,0])).rows).profit==-6
    @test_throws ArgumentError Shock(:shift,[1=>0])
    @test_throws ArgumentError Shock(:entry,[0.1=>1])
    @test_throws ArgumentError simulate(x,h,p,[Shock(:shift,[0=>1])];samples=-1)
    early=causal(:signal,x,y->length(y)==1 ? 1 : 0)
    r=study(x,h,early,[0=>[Shock(:entry,[-1=>1])]];behavior=p->true,exclude_early=true)
    @test ismissing(only(r.reports).reselected.unrestricted.value)
    @test simulate(x,h,early,[Shock(:entry,[-1=>1])]).stats.counterfactual==1
end

@testset "Composition and dependence" begin
    x=ones(9)
    p=Plan(:two,[0,.5,1,.25,0,0,-.5,-1,0])
    runops(ops...;kw...)=simulate(x,Rules(),p,ops;kw...)
    miss=Shock(:omit,[true=>1];scope=e->e.kind==:add)
    cap=Shock(:limit,[1=>1])
    one(ops...)=only(runops(ops...).rows)
    @test one(miss,cap).q[4]==.25
    @test one(cap,miss).q[4]==.5
    @test :adjustment in one(Shock(:size,[.1=>1];scope=e->e.kind==:add)).errors
    @test :order in one(Shock(:reduce,[-2=>1])).errors
    @test :collision in one(Shock(:add,[1=>1])).errors
    law=[0=>1,1=>2]
    @test length(runops(Shock(:shift,law)).rows)==2
    @test length(runops(Shock(:shift,law;group=e->e.trade)).rows)==4
    @test length(runops(Shock(:entry,law),Shock(:exit,law)).rows)==16
    joint=[(0,1)=>3,(1,0)=>1]
    ops=[Shock(k,joint;factor=:ends,group=e->0,pick=f)
         for (k,f) in ((:entry,first),(:exit,last))]
    r=runops(ops...)
    @test length(r.rows)==2 && r.rows[1].weight==.75
    @test r.rows[1].path[end].t==10 && r.rows[2].path[1].t==3
    @test isequal(runops(ops...;samples=30,seed=7).rows,runops(ops...;samples=30,seed=7).rows)
    @test_throws ArgumentError runops(ops...,Shock(:shift,law;factor=:ends))
end

@testset "Frozen and ex ante choices" begin
    x=[0,4,-4,1,0]
    h=Rules(fee=0.)
    pool=[Plan(:a,[0,1,0,0,0]),Plan(:b,[0,0,-1,0,0]),Plan(:c,[0,0,0,1,0])]
    @test length(candidates(x,h,pool,4))==2
    @test length(candidates(x,h,pool,1))==3
    levels=[k=>[Shock(:shift,[0=>9,k=>1])] for k in 0:1]
    runstudy(obj)=study(x,h,pool,levels;behavior=p->p.id!=:c,objective=obj,target=2)
    s=runstudy(:worst)
    a,b=getproperty.(s.reports,:reselected)
    @test a.unrestricted.ids==[:a,:b] && a.necessary && a.cost==3
    @test b.unrestricted.ids==[:c] && !b.attainable && ismissing(b.necessary) && b.advantage==-1
    @test s.boundaries==[(0,1)]
    @test runstudy(:expected).reports[2].reselected.unrestricted.ids==[:b]
    @test length(demo().reports)==2
    # Same support and horizon as H1 maximin, all discrete plans.
    r=[1.,-2,3,-1,4]
    rules=Rules(discrete=true,fee=.25)
    sol=human(r,1,rules)
    allplans=[Plan(i,[0.,q...,0.]) for (i,q) in enumerate(Iterators.product(ntuple(_->-1:1,3)...))]
    result=study(r,rules,vec(allplans),[1=>[Shock(:shift,[j=>1 for j=-1:1])]];
                 behavior=p->any(<(0),p.q))
    @test sol.lo≈sol.hi atol=1e-7
    @test only(result.reports).reselected.unrestricted.value≈sol.lo atol=1e-7
end

@testset "E201 joint, separate endpoints, left/right and scaling in" begin
    tickets=tickets201(1,sample("D003-099"),10000,1000)
    o=first(filter(t->t.lag>0,tickets))
    x=ticks201(o,false)
    h=Rules(fee=fee201,capital=10^8,cap=2.)
    for side in (:L,:R), staged in (false,true)
        rule=staged ? (plan201(o,side,:equal,:up).add==1 ? :up : :down) : :one
        p=plan201(o,side,:equal,rule)
        q=[p.e<=t<p.x ? p.q+p.add*(t>=p.e+5) : 0 for t=-16:37]
        plan=Plan((side,rule),q;ready=1:55)
        @test p.add==(rule!=:one)
        for mode in (:joint,:entry,:exit,:ind), k in (0,1,5)
            law=[j=>1 for j=-k:k]
            ops=mode==:ind ? [Shock(:entry,law),Shock(:exit,law)] :
                [Shock(mode==:joint ? :shift : mode,law)]
            f=simulate(x,h,plan,ops;target=2U201)
            shifts=shifts201(mode,k)
            ref=stats201([o],[p],[x],shifts,mode)
            @test f.stats.rejected==0
            @test length(f.rows)==length(shifts)
            @test f.stats.expected/U201≈ref[6] atol=1e-10
            @test f.stats.worst/U201≈ref[11] atol=1e-10
            @test f.stats.hit≈ref[5]
            for row in f.rows
                i=row.path[1].t-17-p.e
                j=row.path[end].t-17-p.x
                @test (i,j) in shifts
                @test (row.profit,row.cashdd)==trade201(x,p,i,j,mode==:joint)
                @test row.counterfactual==(i<0 || j<0)
            end
        end
    end
end


@testset "Published E204 rows including untriggered tickets" begin
    tickets=tickets201(1,sample("D003-099"),10000,1000)
    rows=filter(s->startswith(s,"F3,99,"),readlines(joinpath(out,"E204.csv")))
    @test length(rows)==8
    for line in rows
        fields=split(line,",")
        side=Symbol(fields[3])
        k=parse(Int,fields[4])
        h=Rules(fee=fee201,capital=10^8)
        ops=[Shock(:shift,[j=>1 for j=-k:k])]
        reports=map(tickets) do o
            p=plan201(o,side,:equal)
            q=[p.e<=t<p.x ? p.q : 0 for t=-16:37]
            simulate(ticks201(o,false),h,Plan(o.at,q),ops;target=2U201).stats
        end
        entered=filter(s->s.frequency>0,reports)
        @test [length(tickets),length(entered),2k+1]==parse.(Int,fields[5:7])
        for (pool,i) in ((entered,8),(reports,11))
            vals=[mean(s.win for s in pool),mean(s.hit for s in pool),
                  mean(s.expected for s in pool)/U201]
            @test all(abs.(vals.-parse.(Float64,fields[i:i+2])).<=5.01e-10)
        end
    end
end
