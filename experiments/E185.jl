isdefined(@__MODULE__,:ac180) || include("clock180.jl")
function batch185()
    io=IOBuffer()
    println(io,"kind,K,side,n,mode,minNet,maxNet,ddN,ddD,loss,principalBad,peakBad,minVsHold,maxVsHold,minVsCut,maxVsCut")
    for h in kinds180,k in ks180,side in 1:2
        scenes=filter(s->s.side==side,scenarios180(:shock,h,k))
        qs=((8,8,8,8,8),(8,2,2,2,2),(8,2,8,8,8))
        paths=Matrix{Int}(undef,length(scenes),3)
        for (i,q) in enumerate(qs)
            dd=0//1
            low=nr=np=0
            for (j,s) in enumerate(scenes)
                t=times180(q,roles180(q),s,main180,h)
                x=cash180(q,s,t,0)
                paths[j,i]=x.g
                low=min(low,x.low)
                nr+=!ok180(x,ac180[2])
                np+=!ok180(x,ac180[3])
                dd=max(dd,dd180(q,s,t,ac180[3]))
            end
            i==1 && continue
            println(io,join((h,k,side,length(scenes),i==2 ? :trim : :recover,
                extrema(paths[:,i])...,numerator(dd),denominator(dd),-low,nr,np,
                extrema(paths[:,i]-paths[:,1])...,extrema(paths[:,i]-paths[:,2])...),","))
        end
        q=qs[1]
        draw=maximum(s->dd180(q,s,times180(q,roles180(q),s,main180,h),ac180[3]),scenes)
        # Hold can breach the peak floor, even though it never trades inside the period.
        data=[cash180(q,s,times180(q,roles180(q),s,main180,h),0) for s in scenes]
        println(io,join((h,k,side,length(scenes),:hold,extrema(paths[:,1])...,numerator(draw),denominator(draw),
            -minimum(x->x.low,data),count(x->!ok180(x,ac180[2]),data),count(x->!ok180(x,ac180[3]),data),
            0,0,extrema(paths[:,1]-paths[:,2])...),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E185.csv"),batch185())
end
