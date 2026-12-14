include("phase3.jl")
include("read3.jl")
function short86(b,den,p,v)
    total=alive=0
    for mask=0:65535
        prev=best=cost=0
        for j=0:15
            y=isodd(mask>>j) ? 6 : 3
            legal=b+prev>=44cost//135
            prev,best=best,legal ? max(best,prev+y-2) : best
            cost+=y
        end
        alive+=(b+best>=44cost//135)
        total+=best
    end
    @assert alive*den==65536p && total*den==65536v
end
function dist86(b;save=false)
    H=45(b+640)
    den=Int128(1)<<100
    current=zeros(Int128,H+1,4)
    next=similar(current)
    current[1+45b,1]=den
    lost=dead=value=width=zero(Int128)
    ds=(0,1,3,4)
    rows=NamedTuple[]
    for n=1:16384
        save && n%256==1 && now()>=limit3 && return
        fill!(next,0)
        width+=4lost
        for (k,d) in enumerate(ds)
            @inbounds for m=0:H
                mass=current[m+1,k]
                mass==0 && continue
                part=mass>>1
                if isodd(mass)
                    lost+=1
                    width+=4
                end
                for y in (3,6)
                    j=m>=45d ? max(0,y-2-d) : 0
                    z=m+45j-44*(y÷3)
                    value+=j*part
                    if z<0
                        dead+=part
                    elseif z>H
                        lost+=part
                    else
                        idx=j==0 ? 1 : j==1 ? 2 : j
                        next[z+1,idx]+=part
                    end
                end
            end
        end
        current,next=next,current
        if n in (16,64,256,1024,4096,16384)
            alive=sum(current)
            @assert alive+dead+lost==den
            n==16 && short86(b,den,alive,value)
            row=(;b,n,den,pl=alive,ph=alive+lost,vl=value,vh=value+width,status="BOUNDED")
            push!(rows,row)
            if save
                file=joinpath(phase3,"E086.csv")
                seen3(file,"$b,$n") || checkpoint3(file,row)
            end
            println((b,n,Float64(alive/den)*sqrt(n),Float64(value/den)/sqrt(n),Float64(width/den)))
        end
    end
    rows
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    for b in (0,4)
        path=joinpath(phase3,"E086.csv")
        seen3(path,"$b,16384") || dist86(b;save=true)
    end
end
