include("phase3.jl")
include("read3.jl")

function conditional87(b)
    reference=Dict(parse(Int,z[2])=>parse.(BigInt,z[3:7]) for z in
        (split(line,',') for line in readlines(joinpath(phase3,"E086.csv"))[2:end]) if parse(Int,z[1])==b)
    den=Int128(1)<<88
    hi=45*(b+480)
    prob=zeros(Int128,hi+1,5)
    gains=similar(prob)
    fill!(gains,0)
    Q=similar(prob)
    G=similar(prob)
    prob[1+45b,1]=den
    loss=dead=paid=err=Int128(0)
    out=NamedTuple[]
    for t=1:4096
        fill!(Q,0)
        fill!(G,0)
        err+=4loss
        for d in (0,1,3,4)
            @inbounds for m=0:hi
                p=prob[m+1,d+1]
                v=gains[m+1,d+1]
                (p==0 && v==0) && continue
                loss+=isodd(p)
                err+=4isodd(p)+isodd(v)
                for z in (1,2)
                    j=m<45d ? 0 : max(0,3z-2-d)
                    a=m+45j-44z
                    share=(v>>1)+j*(p>>1)
                    if a<0
                        dead+=p>>1
                        paid+=share
                    elseif a>hi
                        loss+=p>>1
                        err+=share
                    else
                        Q[a+1,j+1]+=p>>1
                        G[a+1,j+1]+=share
                    end
                end
            end
        end
        prob,Q=Q,prob
        gains,G=G,gains
        if t in (16,64,256,1024,4096)
            p=sum(prob)
            v=sum(gains)
            @assert p+dead+loss==den
            u=Int128(0)
            w=45*(b+4t+2)*loss
            for (d,k) in zip((0,1,3,4),(0,27,57,66)),m=0:hi
                u+=max(0,m-k-114)*prob[m+1,d+1]
                w+=(m-k+90)*prob[m+1,d+1]
            end
            base,pl,ph,vl,vh=reference[t]
            @assert p*base<=ph*den && (p+loss)*base>=pl*den
            @assert (v+paid)*base<=vh*den && (v+paid+err)*base>=vl*den
            row=(;b,n=t,den,u,w,v,paid,err,status="BOUNDED")
            push!(out,row)
            println((b,t,u/(45den),w/(45den),v/(v+paid+err),(v+err)/(v+paid+err)))
        end
    end
    out
end
function run87()
    write3("E087.csv",vcat(conditional87(0),conditional87(4)))
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run87()
