include("E033.jl")
function main34()
    for (g,rho) in enumerate((-.4,0.,.4)),fee in (.05,0.)
        file=joinpath(phase,"E034-$g-$fee.csv")
        lines=isfile(file) ? readlines(file) : ["i,seed,hash,rho,fee,orientation,base,entry,exit,difference,baseQ,entryQ,exitQ,seconds,violation"]
        for i=1:512
            now()<DateTime(2026,12,14,4) || return
            any(startswith("$i,"),lines) && continue
            seed=2010000+1000g+i
            r=randn(Xoshiro(seed),69)
            for j=2:69
                r[j]=rho*r[j-1]+sqrt(1-rho^2)*r[j]
            end
            hash=bytes2hex(sha256(reinterpret(UInt8,r)))
            u=scan33(r,3,fee)
            v=scan33(reverse(r),3,fee)
            @assert maximum(abs,u.val[1:2,:]-v.val[1:2,[1,3,2]])<1e-8
            for (orient,s) in (("forward",u),("reverse",v))
                push!(lines,join((i,seed,hash,rho,fee,orient,s.val[3,:]...,s.val[3,2]-s.val[3,3],
                  (join(z,":") for z in s.wit[3,:])...,s.elapsed,s.err),','))
            end
            (i%32==0) && atomic(io->foreach(s->println(io,s),lines),file)
        end
    end
    result=NamedTuple[]
    for g=1:3,fee in (.05,0.)
        r=table("E034-$g-$fee.csv")
        @assert length(r)==1024 && all(r[i].i==r[i+1].i==((i+1)÷2) for i=1:2:1024)
        contrasts=[(r[i].difference+r[i+1].difference)/2 for i=1:2:length(r)]
        a=count(>(1e-8),contrasts)
        b=count(<(-1e-8),contrasts)
        p=min(1.,Float64(2sum(binomial(big(a+b),j) for j=0:min(a,b))/big(2)^(a+b)))
        push!(result,(;rho=r[1].rho,fee,exitWorse=a,entryWorse=b,tie=512-a-b,p,adjusted=min(1.,6p),
            delta=mean(contrasts),base=mean(x.base for x in r),entry=mean(x.entry for x in r),exit=mean(x.exit for x in r)))
    end
    writetable("summary034.csv",result)
end
main34()
