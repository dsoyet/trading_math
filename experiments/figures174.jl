function read174(name)
    lines=readlines(joinpath(@__DIR__,"../results/"*name*".csv"))
    fields=Tuple(Symbol.(split(first(lines),',')))
    parsefield(s)=something(tryparse(Int,s),s)
    [NamedTuple{fields}(Tuple(parsefield.(split(l,',')))) for l in lines[2:end]]
end
function figure174()
    a=read174("E174")
    v=read174("E176")
    c=read174("E179")
    n(s,m)=only(x.value for x in a if x.case==s && x.mode==m && x.account=="U" && x.update==0)
    io=IOBuffer()
    put(t)=println(io,t)
    rect(x,y,w,h,color)=put("""<rect x="$x" y="$y" width="$w" height="$h" rx="4" fill="$color"/>""")
    text(x,y,t,size=18,color="#20364b",align="start")=put("""<text x="$x" y="$y" fill="$color" font-size="$size" text-anchor="$align">$t</text>""")
    line(t,color,w=3)=put("""<polyline points="$t" stroke="$color" fill="none" stroke-width="$w"/>""")
    dot(x,y,c)=put("""<circle cx="$x" cy="$y" r="5" fill="$c"/>""")
    teal="#08756f"
    clay="#b3471f"
    ink="#20364b"
    grey="#617383"
    put("""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1200" viewBox="0 0 1440 1200">""")
    rect(0,0,1440,1200,"#f2f5f7")
    put("""<g font-family="Arial, Microsoft YaHei, sans-serif">""")
    text(46,55,"价格、时间与仓位管理    /    何时必须减仓再回补？",33)
    text(46,92,"同一终点 +84，途中可能回撤 32 或继续上涨 4。禁止在 128 期内回补时，峰值保护的机会成本取决于回撤预算。",20)
    for (i,(x,y)) in enumerate(((40,124),(733,124),(40,653),(733,653)))
        rect(x,y,663,502,"white")
    end
    text(66,171,"01   峰值回撤上限与保证净利",24)
    for y in 400:50:650
        yy=550-(y-400)
        line("128,$yy 644,$yy","#d4dfe3",1)
        text(114,yy+6,y,16,grey,"end")
    end
    for (key,color,offset) in ((:best,teal,-13),(:avoid,clay,24))
        rows=filter(x->x.account=="P" && x.e==200 && x.fine==0,c)
        pts=String[]
        for (j,r) in enumerate(rows)
            x=155+(j-1)*92
            y=950-r[key]
            push!(pts,"$x,$y")
            dot(x,y,color)
            text(x,y+offset,r[key],16,color,"middle")
            key==:best && text(x,583,"$(r.D)%",17,grey,"middle")
        end
        line(join(pts," "),color)
    end
    text(70,214,"允许回补",18,teal)
    text(205,214,"禁止快速回补",18,clay)
    text(70,249,"本金保护两组均为 656。初始权益为 200。",17,grey)
    text(760,171,"02   到达同一不利价位 −12 时的仓位",24)
    text(760,212,"B 价格",18,ink)
    text(890,212,"C 时间",18,clay)
    text(1020,212,"D 双约束",18,teal)
    for y in 0:2:8
        yy=538-32y
        line("809,$yy 1330,$yy","#d4dfe3",1)
        text(796,yy+6,y,16,grey,"end")
    end
    for (m,col,delta) in (("B",ink,-8),("C",clay,0),("D",teal,8))
        pts=String[]
        for r in filter(x->x.mode==m,v)
            x=850+145*(div(r.arrival,256)-1)+delta
            y=538-32r.optMin
            push!(pts,"$x,$y")
            dot(x,y,col)
            m=="C" && text(x,575,r.arrival,17,grey,"middle")
        end
        line(join(pts," "),col)
    end
    text(760,607,"横轴为到达期数，曲线横向微移以显示并列值。",16,grey)
    text(66,699,"03   A 与 F 的选择边界",24)
    text(66,738,"各格为 A / F。列为启动偏移半径，行为速度误差。",17,grey)
    for k in 0:4
        x=141+107k
        text(x+50,792,64k,18,ink,"middle")
        for l in 0:2
            y=808+76l
            k==0 && text(125,y+39,"±$(25l)%",17,grey,"end")
            w,b=[n("grid$k$l",m) for m in ("A","F")]
            rect(x,y,100,65,w>b ? "#fce1cf" : w<b ? "#c3e9e3" : "#e9edf1")
            text(x+50,y+39,"$w / $b",16,ink,"middle")
        end
    end
    text(69,1085,"橙色 A 更高",18,clay)
    text(250,1085,"青色 F 更高",18,teal)
    text(430,1085,"灰色 两者均为零",18,grey)
    text(69,1126,"无账户下限，基准为先逆行后反弹的 wave。",16,grey)
    text(760,699,"04   反弹与反转下的反馈保证净利",24)
    text(760,740,"浅色为反弹或延续，深色为再加入反转可能。",17,grey)
    for (j,m) in enumerate(("A","B","C","D","E","F","U"))
        y=777+(j-1)*48
        text(772,y+20,m)
        for (s,d,col) in (("pair",0,"#96d2c9"),("fork",17,teal))
            val=n(s,m)
            rect(815,y+d,max(1,val),14,col)
            text(823+val,y+d+13,val,15,ink)
        end
    end
    text(760,1130,"U 为同一信息条件下的自由管理上界。",16,grey)
    put("</g></svg>")
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/dynamic174.svg"),figure174())
end
