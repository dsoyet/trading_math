isdefined(@__MODULE__, :Cash163) || include("clock163.jl")
# Binary long/short interval DP with arbitrary nominal dates.
function free167(r,n,k,spacing,origin)
    @assert spacing>=max(1,2k) && origin>=k && length(r)>=origin+n+k
    p=[0;cumsum(r)]
    v=zeros(Int,n+1)
    lo=similar(v)
    hi=similar(v)
    buy=sell=typemin(Int)÷2
    for t in 0:n
        w=@view p[origin+1+t-k:origin+1+t+k]
        lo[t+1],hi[t+1]=extrema(w)
        t<spacing && continue
        j=t-spacing
        pre=v[max(0,j-spacing)+1]
        buy=max(buy,pre-hi[j+1]-1)
        sell=max(sell,pre+lo[j+1]-1)
        v[t+1]=max(v[t],buy+lo[t+1]-1,sell-hi[t+1]-1)
    end
    v[end]
end
# Best flat cash intercept by current quantity, before the next action.
function small167(r,n,k,h,origin,cap)
    @assert h>=max(1,2k) && origin>=k && length(r)>=origin+n+k
    p=[0;cumsum(r)]
    v=fill(-10^8,9,n+1)
    v[5,:].=0
    for t in 0:n
        lo,hi=extrema(@view p[origin+1+t-k:origin+1+t+k])
        for (i,y) in enumerate(-8:2:8)
            t>0 && (v[i,t+1]=max(v[i,t+1],v[i,t]))
            for (j,x) in enumerate(-8:2:8)
                (x==y || x*y<0 || (x==0 && abs(y)>cap)) && continue
                old=t<h ? (x==0 ? 0 : -10^8) : v[j,t-h+1]
                cash=old+(x-y)*(x>y ? lo : hi)-abs(x-y)
                v[i,t+1]=max(v[i,t+1],cash)
            end
        end
    end
    v[5,end]
end
function output167()
    io=IOBuffer()
    println(io,"path,K,spacing,A,B,F25,F50,F75,C25,C50,C75")
    for i in 1:24
        r=long166(i)
        for k in (0,1,2,4,8,16,32,64,128,256,512,640),h in unique((max(1,2k),max(128,2k)))
            u=free167(r,1280,k,h,2048)
            c=map(a->small167(r,1280,k,h,2048,a),(2,4,6,8))
            @assert c[4]==8u
            println(io,join((i,k,h,8u,8u,2u,4u,6u,c[1:3]...),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E167.csv"),output167())
end
