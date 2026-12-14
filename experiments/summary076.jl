include("E076.jl")
function verify76(z,minimumheld=40)
    x=d049(z.i,z.side)
    z.rev==1 && reverse!(x)
    E=timing(1,Symbol(z.kind))
    gap=maximum(last,E)-minimum(first,E)
    states=Set([(50,50)])
    start=0
    for f in split(z.plan,'|';keepempty=false)
        a,b,d=parse.(Int,split(f,':'))
        @assert start<=a<b<=32 && abs(d)==1 && b-a<=z.cap
        start=b+gap
        target=empty(states)
        for (u,v) in E
            @assert b+v>a+u
            for (e,m) in states
                E1=e-1
                M=m
                for i=a+1+u:b+2+v
                    if i==b+2+v
                        E1-=1
                    elseif i>a+1+u
                        E1+=2d*x[i]
                    end
                    M=max(M,E1)
                    @assert z.mode!=1 || M-E1<=5
                    @assert z.mode<2 || 10*E1>=9M
                    @assert z.mode!=3 || i==b+2+v || E1>=minimumheld
                end
                push!(target,(E1,M))
            end
        end
        states=target
    end
    @assert minimum(first,states)-50==z.best
end
function summary76()
    rs=rows3("E076.csv")
    D=Dict((z.i,z.side,z.rev,z.kind,z.mode,z.cap)=>z for z in rs)
    @assert length(D)==length(rs)==6144
    for z in rs
        verify76(z)
        if z.mode<2
            other=z.kind=="entry" ? "exit" : z.kind=="exit" ? "entry" : z.kind
            @assert D[z.i,z.side,1-z.rev,other,z.mode,z.cap].best==z.best
        end
    end
    for i in (1,25),m=0:3
        g=filter(t->i<=t.i<i+24 && t.rev==0 && t.mode==m && t.cap==32,rs)
        h=filter(t->t.kind=="entry",g)
        diff=[t.best-D[t.i,t.side,0,"exit",m,32].best for t in h]
        println((i,m)," ",[count(==(k),sign.(diff)) for k=-1:1]," long ",count(t->100D[t.i,t.side,0,t.kind,m,4].best<99t.best,g),"/",count(t->t.best>0,g)," lost ",count(t->t.best>t.single,g))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary76()
