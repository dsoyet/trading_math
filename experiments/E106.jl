include("E105.jl")
function search106()
    for H=5:12,a=34:42,b in (32,64,96,128),d in (4,8,12,16,24),R=5:H+3,e in (4,8,16,24,32,48)
        b+d*(H+1)+e*(R-3)<512 || continue
        x=fast105(H,a,b,d,R,e)
        isnothing(x) && continue
        if x.branch==:mix
            println(x)
            return x
        end
    end
    nothing
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run105("E106",search106())
