
    !截面的气动参数分布
    subroutine CpDistribution()
    use MODULE_CFD
    implicit none

    !Cp压力系数；Cf壁面摩擦力系数；vctrT速度梯度；pwall1/2分别为节点1/2的压力；x,y,z（1/2）分别为节点1,2的三方向坐标
    !rat截面左右网格点按距离插值的比例；p1/2为无量纲压力；Cmu为粘性系数；ftr无量纲粘性系数；Tm温度
    !定义字符串数组，用于存储Cp截面的文件名

    real*8 Cp,Cf(2:4),vctrT(2:4),Qt,Qt1,Qt2,pwall1,pwall2,x1,y1,z1,x2,y2,z2,rat,p1,p2,Cmu,ftr,Tm    !定义变量
    integer i,j,m,n,nf,jd,L,n1,n2,nk,GrdNodSum
    character*50 CpName(100)
    
    !将各截面的文件名输入字符串中
    do n = 1,NCUT   !赋值
	    if(n < 10) then
            write(CpName(n),"('./Output/Cp',I1,'.plt')") n
        else
            write(CpName(n),"('./Output/Cp',I2,'.plt')") n
        endif
    enddo

    do n = 1,NCUT
        open(3,file = trim(CpName(n)))     !trim 去掉字符串右边的空格

        if(NXJSLX == 0) write(3,*) 'VARIABLES=X,Cp,Y,Z'
        if(NXJSLX > 0) write(3,*) 'VARIABLES=X,Cp,Cf,Y,Z'
        if(MFCUT(n) > 0) write(3,*) 'zone t="",n=',NNPCUT(n)-NNPCUT(n-1),',e= ',NGCUT(n)-NGCUT(n-1),',f=fepoint,et=lineseg'

        do i = NGCUT(n-1)+1,NGCUT(n)
            do L = 1,2  !循环两个点
                nk = NPVCUT(L,i)
                
                !截面网格编号（非结构网格不能保证截面恰好过节点，故记录截面左右节点，按距离插值得到截面上的流场状态参量）
                n1 = NODCUTTONOD(1,nk); n2 = NODCUTTONOD(2,nk)
                pwall1 = YSBL_JD(5,n1); pwall2 = YSBL_JD(5,n2)   !壁面压力赋值

                !网格节点坐标赋值
                x1 = ZB_JD(2,n1); y1 = ZB_JD(3,n1); z1 = ZB_JD(4,n1)    !网格节点
                x2 = ZB_JD(2,n2); y2 = ZB_JD(3,n2); z2 = ZB_JD(4,n2)

                !按距离确定插值比例系数
                rat = (YCUT(n)-y2)/(y1-y2)

                !压力无量纲化
                p1 = 2./LLMHS/LLMHS*(pwall1-1./GAMMA_NS); p2 = 2./LLMHS/LLMHS*(pwall2-1./GAMMA_NS)

                !计算摩擦系数
                if(NXJSLX > 0) then
                    
                    !找n1点邻居网格，判断网格是否在壁面上，如是继续执行，如否，报错
                    do j = JDLJWGXH(n1-1)+1,JDLJWGXH(n1)
                        m = JDLJWG(j)
                        if(SFKY_WG(m) == 1) cycle

                        do jd = WGSYMXH(m-1)+1,WGSYMXH(m)   !找一个物面网格
                            nf = WGSYM(jd)
                            if((MLJWG(2,nf) < 0) .and. (MLJWG(2,nf) >= -BJZS_WM)) exit
                        enddo
                        if(jd <= WGSYMXH(m)) exit
                    enddo
                    if(j > JDLJWGXH(n1)) write(*,*) 'Something wrong on node:',n1   !输出提示
                    
                    !计算速度梯度（此处需要修改，引入壁面运动速度）
                    if(SSJBS > DCDDCS)then
                        vctrT(:) = rat*(YSBL_JD(2:4,n1)-VGRDNOD(2:4,n1))+(1.-rat)*(YSBL_JD(2:4,n2)-VGRDNOD(2:4,n2))
                    else
                        vctrT(:) = rat*YSBL_JD(2:4,n1)+(1.-rat)*YSBL_JD(2:4,n2)
                    endif
                    vctrT(:) = vctrT(:)/DWMZXJL(m)

                    Tm = GAMMA_NS*YSBL_JD(5,n1)/YSBL_JD(1,n1)   !节点1温度
                    CMu = GAMMA_NS*YSBL_JD(5,n2)/YSBL_JD(1,n2)  !节点2温度
                    Tm = rat*Tm+(1.-rat)*CMu                    !插值截面上的温度
                    CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)    !Sutherland公式计算粘性系数
                    !if(NXJSLX < 10) ftr = 2./LLMHS/LLMHS*CMu/LNS    !层流
                    !if(NXJSLX >= 20) ftr = 2./LLMHS/LLMHS*(TLNX(m)+CMu)/LNS !湍流
                    ftr = 2./LLMHS/LLMHS*CMu/LNS                !壁面上TLNX == 0   !Liao
                    Cf(:) = ftr*vctrT(:)
                endif

                if(SFGYH == 1) then
                    ftr= (rat*x1+(1.-rat)*x2-XMAXMINCUT(2,n))/(XMAXMINCUT(1,n)-XMAXMINCUT(2,n))
                else
                    ftr=rat*x1+(1.-rat)*x2
                endif
                
                !输出无粘结果：x,cp,y,z
                if(NXJSLX == 0) then
                    write(3,"(4(F13.6,2X))") ftr, rat*p1+(1.-rat)*p2, YCUT(n), rat*z1+(1.-rat)*z2
                    
                !输出粘性结果：x,Cp,Cf,y,z
                else
                    write(3,"(5(F13.6,2X))") ftr, rat*p1+(1.-rat)*p2, .slqm. Cf(:), YCUT(n), rat*z1+(1.-rat)*z2
                endif

                if(MFCUT(n) == 0) exit
            enddo
        enddo

        if(MFCUT(n) > 0) then       !输出边
            do i = NGCUT(n-1)+1,NGCUT(n)
                write(3,*) NPVCUT(:,i)-NNPCUT(n-1)
            enddo
        endif
        close(3)
    enddo
    end subroutine CpDistribution
