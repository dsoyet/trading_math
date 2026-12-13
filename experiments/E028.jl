include("../src/data.jl")
using Dates
const N=2^22
const H=30000
const pathdir=joinpath(root,"datasets","D017")
function runs(x,k)
    wins=Float64[]
    loss=0.
    nl=nw=neg=long4=long16=long64=0
    sumplus=0.
    s=sum(view(x,H+1-k:H+1+k))
    d=sign(s)
    l=0
    gain=0.
    checksum=0.
    for i=1:N
        j=H+i
        if i>1
            s+=x[j+k]-x[j-k-1]
        end
        if i%131072==1
            exact=sum(view(x,j-k:j+k))
            @assert abs(exact-s)<1e-7
            s=exact
        end
        if sign(s)!=d
            if gain>0
                push!(wins,gain)
                nw+=l
            elseif gain<0
                loss-=gain
                nl+=l
                neg+=1
            end
            long4+=l>=4
            long16+=l>=16
            long64+=l>=64
            d=sign(s)
            gain=0.
            l=0
        end
        @assert d!=0
        l+=1
        gain+=d*x[j]
        checksum+=d*x[j]
        sumplus+=abs(s)/(2k+1)
    end
    if gain>0
        push!(wins,gain)
        nw+=l
    elseif gain<0
        loss-=gain
        nl+=l
        neg+=1
    end
    long4+=l>=4
    long16+=l>=16
    long64+=l>=64
    sort!(wins;rev=true)
    w=length(wins)
    total=sum(wins)
    @assert nw+nl==N && abs(total-loss-checksum)<1e-5
    n=w+neg
    ratio=neg==0 ? missing : (total/w)/(loss/neg)
    (;n,w,neg,winrate=w/n,meanwin=total/w,meanloss=neg==0 ? missing : loss/neg,payoff=ratio,
      duration=N/n,winT=nw/w,lossT=neg==0 ? missing : nl/neg,tail4=long4/n,tail16=long16/n,tail64=long64/n,
      top20=sum(view(wins,1:cld(w,5)))/total,top5=sum(view(wins,1:cld(w,20)))/total,
      signed=(total-loss)/n,gross0=checksum,uniformUpper=sumplus)
end
function main(g)
    mkpath(pathdir)
    file=joinpath(out,"phase2","E028-$g.csv")
    hdr="id,seed,hash,K,seconds,n,w,neg,winrate,meanwin,meanloss,payoff,duration,winT,lossT,tail4,tail16,tail64,top20,top5,signed,gross0,uniformUpper"
    rows=isfile(file) ? readlines(file) : [hdr]
    for i=g:4:16
        id="D017-"*lpad(i,2,'0')
        seed=1710000+i
        x=randn(Xoshiro(seed),N+2H)
        sha=bytes2hex(sha256(reinterpret(UInt8,x)))
        filex=joinpath(pathdir,id*".bin")
        isfile(filex) || atomic(io->write(io,x),filex)
        @assert digest(filex)==sha
        for k in (0,1,3,10,20,50,100,200,500,1000,3000,10000,30000)
            now()<DateTime(2026,12,14,4) || return
            key="$id,$seed,$sha,$k,"
            any(startswith(key),rows) && continue
            t=@timed runs(x,k)
            push!(rows,key*join((t.time,values(t.value)...),','))
            atomic(io->foreach(s->println(io,s),rows),file)
        end
        println(now()," ",id)
        flush(stdout)
    end
end
main(parse(Int,only(ARGS)))
