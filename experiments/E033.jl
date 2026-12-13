include("tables.jl")
using Dates

const C=25.
function choices(r,h,d,fee)
    n=length(r)-2h
    N=length(r)
    pnl=zeros(N,N)
    amount=zeros(N,N)
    fraction=zeros(N,N)
    for a=1:N
        peak=C
        e=C-fee
        H=fee
        D=fee/C
        for b=a:N
            e+=d*r[b]
            peak=max(e,peak)
            H=max(H,peak-e)
            D=max(D,1-e/peak)
            pnl[a,b]=e-fee-C
            amount[a,b]=max(H,peak-e+fee)/C
            fraction[a,b]=max(D,1-(e-fee)/peak)
        end
    end
    pnl,amount,fraction
end
function scan33(r,h,fee=.05)
    t=time()
    n=length(r)-2h
    val=zeros(3,3)
    wit=fill((0,0,0),3,3)
    for d in (-1,1)
        p,H,D=choices(r,h,d,fee)
        for i=1:n-h,j=i+h:n,k=1:3
            x=Inf
            y=z=0.
            for s=-h:h
                a=h+i+(k==2 ? s : 0)
                b=h+j+(k==3 ? s : 0)
                x=min(x,p[a,b])
                y=max(y,H[a,b])
                z=max(z,D[a,b])
            end
            for mode=1:3
                if x>val[mode,k] && (mode==1 || (mode==2 ? y : z)<=.05)
                    val[mode,k]=x
                    wit[mode,k]=(i,j,d)
                end
            end
        end
    end
    elapsed=time()-t
    err=0.
    for mode=1:3,k=1:3
        i,j,d=wit[mode,k]
        d==0 && continue
        best=Inf
        for s=-h:h
            a=h+i+(k==2 ? s : 0)
            b=h+j+(k==3 ? s : 0)
            e=C .+ cumsum([0.;-fee;d.*r[a:b];-fee])
            peak=accumulate(max,e)
            best=min(best,e[end]-C)
            if mode>1
                viol=mode==2 ? maximum(peak.-e)/C : maximum(1 .- e./peak)
                err=max(err,viol-.05)
            end
        end
        err=max(err,abs(best-val[mode,k]))
    end
    @assert err<1e-8 && all(val[:,1].+1e-8 .>= val[:,2:3]) && all(val[2,:].<=val[3,:].+1e-8)
    (;val,wit,elapsed,err)
end
function main33()
    file=joinpath(phase,"E033.csv")
    lines=isfile(file) ? readlines(file) : ["i,seed,hash,orientation,risk,base,entry,exit,difference,baseQ,entryQ,exitQ,seconds,violation"]
    for i=1:512
        now()<DateTime(2026,12,14,4) || return
        any(startswith("$i,"),lines) && continue
        seed=1910000+i
        r=randn(Xoshiro(seed),69)
        hash=bytes2hex(sha256(reinterpret(UInt8,r)))
        u=scan33(r,3)
        v=scan33(reverse(r),3)
        @assert maximum(abs,u.val[1:2,:]-v.val[1:2,[1,3,2]])<1e-8
        for (orient,s) in (("forward",u),("reverse",v)),(m,risk) in enumerate(("free","amount","fraction"))
            push!(lines,join((i,seed,hash,orient,risk,s.val[m,:]...,s.val[m,2]-s.val[m,3],
               (join(z,":") for z in s.wit[m,:])...,s.elapsed,s.err),','))
        end
        (i%32==0) && atomic(io->foreach(s->println(io,s),lines),file)
    end
    for (risk,g) in grouped(x->x.risk,table("E033.csv"))
        contrasts=[(g[i].difference+g[i+1].difference)/2 for i=1:2:length(g)]
        a=count(>(1e-8),contrasts)
        b=count(<(-1e-8),contrasts)
        p=min(1.,Float64(2sum(binomial(big(a+b),j) for j=0:min(a,b))/big(2)^(a+b)))
        println((risk,a,b,p,mean(contrasts),mean(x.base for x in g),mean(x.entry for x in g),mean(x.exit for x in g)))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main33()
