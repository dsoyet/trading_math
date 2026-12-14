include("phase3.jl")
include("read3.jl")
function d082(i,rho)
    n=1<<21
    x=randn(Xoshiro(8210000+i),n+65534)
    k=sqrt(1-rho*rho)
    p=zeros(length(x)+1)
    for j in eachindex(x)
        j>1 && (x[j]=rho*x[j-1]+k*x[j])
        p[j+1]=p[j]+x[j]
    end
    x,p
end
function case145(i,rho,m,x,p)
    K=m÷2
    n=1<<21
    start=32768
    last=start+n-1
    @assert start-K>=1 && last+K<=length(x)
    side=trades=long=days=longdays=0
    a=start
    pos=lp=net=ln=0.
    wins=Float64[]
    for t=start:last
        g=(1-rho)*(p[t+K+1]-p[t-K])+rho*(x[t-K]+x[t+K])
        @assert g!=0
        s=g>0 ? 1 : -1
        s==side && continue
        if a>start
            l=t-a
            y=side*(p[t]-p[a])
            days+=l
            trades+=1
            net+=y
            if y>0
                pos+=y
                push!(wins,y)
            end
            if l>K
                long+=1
                longdays+=l
                ln+=y
                lp+=max(y,0.)
            end
        end
        a=t
        side=s
    end
    sort!(wins;rev=true)
    top(f)=sum(@view(wins[1:ceil(Int,f*length(wins))]))
    r(a,b)=b==0 ? missing : a/b
    t20=top(.2)
    t25=top(m^(-.25))
    t50=top(m^(-.5))
    @assert 0<days<n && 0<long<trades && lp<=pos
    (;i,rho,m,trades,long,days,longdays,net,ln,pos,lp,winners=length(wins),t20,t25,t50,
      bycount=r(long,trades),bytime=r(longdays,days),bynet=r(ln,net),bypos=r(lp,pos),
      f20=r(t20,pos),f25=r(t25,pos),f50=r(t50,pos),status="COMPLETE")
end
function run145(;audit=false)
    file=joinpath(phase3,"E145.csv")
    rows=NamedTuple[]
    for i=1:8,rho in (-.8,0.,.8)
        !audit && now()>=limit3 && return
        x,p=d082(i,rho)
        for m in (31,255,2047,16383,65535)
            !audit && seen3(file,"$i,$rho,$m") && continue
            z=case145(i,rho,m,x,p)
            audit ? push!(rows,z) : checkpoint3(file,z)
        end
    end
    audit && write3("E145.csv",rows)
    for ((rho,m),a) in groups3(z->(z.rho,z.m),rows3("E145.csv"))
        @assert length(a)==8
        f(j)=sum(getproperty(t,j) for t in a)
        println((rho,m),round.([f(:days)/8/(1<<21),f(:long)/f(:trades),f(:longdays)/f(:days),f(:ln)/f(:net),
            f(:lp)/f(:pos),f(:t20)/f(:pos),f(:t25)/f(:pos),f(:t50)/f(:pos)];digits=4))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run145()
