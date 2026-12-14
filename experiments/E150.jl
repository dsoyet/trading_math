include("E149.jl")
function case150(k,j)
    n=4^j
    B=round(Int,(k==1 ? .65 : 1.25)*log(n))
    r=log(rates149(k,(3,3)).lo/2^32)
    u=log(rates149(k,k==1 ? (1,1) : (2,1)).lo/2^32)
    a=B-log(n)/r
    s=n*exp(-u*a)
    h=round(Int,a)
    pol=zeros(UInt8,2,B+1,n)
    v=zeros(Int,2,B+1,6)
    for t=1:n,i=1:2,D=0:B
        best=0
        for z=1:4
            w,l=actions149[z]
            d=w+l
            (d>t || D+l>B) && continue
            p=p149(k,i,w)
            b=mod(t-d,6)+1
            q=fld((16-2p)*l*scale149+(16-p)*v[1,max(D-l,0)+1,b]+p*v[2,D+l+1,b],16)
            if q>best
                best=q
                pol[i,D+1,t]=z
            end
        end
        v[i,D+1,mod(t,6)+1]=best
    end
    lo=v[1,1,mod(n,6)+1]
    @assert lo==only(dp149(k,B,(n,),(0,0)))
    den=Int128(1)<<90
    mass=zeros(Int128,2,B+1,6)
    mass[1,1,1]=den
    M=idle=reward=stop=early=band=late=zero(Int128)
    for t=0:n,i=1:2,D=0:B
        b=mod(t,6)+1
        x=mass[i,D+1,b]
        x==0 && continue
        mass[i,D+1,b]=0
        z=t==n ? 0 : Int(pol[i,D+1,n-t])
        if z==0
            idle+=x*(n-t)
            stop+=x
            continue
        end
        w,l=actions149[z]
        @assert D+l<=B && t+w+l<=n
        if k==1 ? w>0 : z!=3-i
            if D<h-1
                early+=x
            elseif D>h+1
                late+=x
            else
                band+=x
            end
        end
        p=p149(k,i,w)
        y=x*(16-p)÷16
        f=x*p÷16
        M+=x-y-f
        reward+=(y-f)*l
        c=mod(t+w+l,6)+1
        mass[1,max(0,D-l)+1,c]+=y
        mass[2,D+l+1,c]+=f
    end
    @assert stop+M==den
    @assert reward+n*M>=lo*(den÷scale149) && reward-n*M<=(lo+n)*(den÷scale149)
    R=k==1 ? 3//4 : 23//32
    loss=R*n-lo//scale149
    (;k,n,B,h,lo,M=string(M),idle=idle/den,early=early/den,band=band/den,late=late/den,
       a,s,ratio=loss/s,share=band/den/s,status="BOUNDED")
end
function run150()
    rows=NamedTuple[]
    for k=1:2,j=4:9
        now()+Second(10)<limit3 || error("deadline")
        push!(rows,case150(k,j))
    end
    write3("E150.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run150()
