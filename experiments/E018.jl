include("../src/data.jl")
# Counts a fully observed central win, a possibly winning start, and confirmed W/L starts.
function trial!(x,b,rng,rho,k,H)
    randn!(rng,x)
    for t=2:length(x)
        x[t]=rho*x[t-1]+sqrt(1-rho^2)*x[t]
    end
    s=sum(view(x,1:2k+1))
    for t in eachindex(b)
        if t>1
            s+=x[t+2k]-x[t-1]
        end
        b[t]=(1-rho)*s+rho*(x[t]+x[t+2k])>0
    end
    j=H+1
    l=u=j
    while l>1 && b[l-1]==b[j]
        l-=1
    end
    while u<length(b) && b[u+1]==b[j]
        u+=1
    end
    seen=l>1 && u<length(b)
    starts=l==j
    gain=(b[j] ? 1 : -1)*sum(view(x,l+k:u+k))
    win=seen && gain>0
    (win,starts && (win || !seen),starts && win,starts && seen && gain<0,!seen)
end
function main()
    file=joinpath(out,"phase2","E018.csv")
    rows=isfile(file) ? readlines(file) : ["rho,K,seed,H,N,F,win_time_lb,start_win_ub,confirmed_win,confirmed_loss,unresolved,delta_lb,hoeffding12,hoeffding36,winlb36,losslb36"]
    N=50000
    for (g,rho) in enumerate((-.8,0.,.8)),k in (1,3,10,20)
        seed=1310000+100g+k
        any(startswith("$rho,$k,$seed,"),rows) && continue
        F=acos(1-(1-rho)/(1+rho+2k*(1-rho)))/π
        H=ceil(Int,12/F)
        rng=Xoshiro(seed)
        x=zeros(2H+1+2k)
        b=fill(false,2H+1)
        counts=zeros(Int,5)
        for i=1:N
            counts.+=trial!(x,b,rng,rho,k,H)
        end
        p,a,w,l,unknown=counts./N
        delta=F*p-a
        eps12=sqrt(log(1200)/(2N))
        eps36=sqrt(log(3600)/(2N))
        # Range [-1,F] includes unresolved starts.
        push!(rows,join((rho,k,seed,H,N,F,p,a,w,l,unknown,delta,delta-(1+F)*eps12,
                         delta-(1+F)*eps36,w-eps36,l-eps36),','))
        atomic(io->foreach(s->println(io,s),rows),file)
    end
end
main()
