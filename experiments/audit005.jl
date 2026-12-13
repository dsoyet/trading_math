include("../src/data.jl")
const folder=joinpath(out,"phase2","E005")
function verify005()
    result=["id,K,minprofit,maxprofit,upper,lower_error,upper_error,lambda_sum_error,q_violation,sha256"]
    for d=1:6
        rows=split.(readlines(joinpath(folder,"D00$d.csv"))[2:end],',')
        @assert length(rows)==500
        for i=1:100
            id="D00$d-"*lpad(i,3,'0')
            r=window(sample(id),10000,20)
            n=length(r)-40
            prev=Inf
            for (j,k) in enumerate((0,1,3,10,20))
                f=rows[(j-1)*100+i]
                @assert f[1]==id && parse(Int,f[2])==k && n==parse(Int,f[3])
                s=parse(Float64,f[4])
                @assert s==mean(abs,r[21:end-20])
                file=joinpath(folder,"$id-$k.bin")
                q,w=open(file) do io
                    q=read!(io,zeros(n))
                    w=read!(io,zeros(2k+1))
                    @assert eof(io)
                    q,w
                end
                @assert maximum(abs,q)<=1 && minimum(w)>=0 && abs(sum(w)-1)<1e-10
                vals=zeros(2k+1)
                z=zeros(n)
                for a=-k:k
                    for t=1:n
                        vals[a+k+1]+=r[t+20+a]*q[t]
                        z[t]+=r[t+20+a]*w[a+k+1]
                    end
                end
                lo=minimum(vals)/s
                hi=sum(abs,z)/s
                e1=abs(lo-parse(Float64,f[6]))
                e2=abs(hi-parse(Float64,f[7]))
                @assert maximum((e1,e2,abs(hi-lo),lo-prev))<1e-6
                @assert lo>=-1e-6 && abs(lo/n-parse(Float64,f[11]))<1e-9
                prev=lo
                push!(result,join((id,k,lo,maximum(vals)/s,hi,e1,e2,abs(sum(w)-1),max(0,maximum(abs,q)-1),digest(file)),','))
            end
        end
    end
    atomic(io->foreach(s->println(io,s),result),joinpath(folder,"audit.csv"))
end
verify005()
