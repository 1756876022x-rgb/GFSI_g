

!输出物面流体力给GFSI
subroutine Force2GFSI()
    use MODULE_CFD
    implicit none
    integer j,k,m,mb,nf,kj,i  !定义变量
    real*8 Tm,CMu,ftr,ds,vctr(2:4),vctrT(2:4),VgrdF(2:4)

    i = 0
    if(.not. allocated(PTAO)) allocate(PTAO(2:4,WGZS_BJ(BJZS_WM)))

    do k = 1,BJZS_WM    !分段输出
        do mb = WGZS_BJ(k-1)+1,WGZS_BJ(k)
            i = i + 1
            
	        m = WG_BJDYWG(mb)
	        do j = WGSYMXH(m-1)+1,WGSYMXH(m)    !找到面
	            nf = WGSYM(j); if(MLJWG(2,nf) == -k) exit
            enddo

            !Euler
            if(NXJSLX == 0) then

                PTAO(2:4,i) = YSBL(5,m)*FXSL_MX(:,nf)

            !NS
            else
            
                !面心网格运动速度
                if(SSJBS > DCDDCS)then
                    call Vgrdf_Node(nf,VgrdF)
                else
                    VgrdF(:)=0.
                endif

                !计算切向速度的梯度vctrT和摩擦系数ftr
                vctrT(:) = (YSBL(2:4,m) - VgrdF(2:4))/DWMZXJL(m)

 	            dS = .slqm. FXSL_MX(:,nf)
	            Tm = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
                CMu = (Tm**1.5)*(LLWD+110)/(Tm*LLWD+110)
		        !if(NXJSLX < 10) ftr = CMu*dS/LNS    !层流
		        !if(NXJSLX >= 20) ftr = (TLNX(m)+CMu)*dS/LNS !湍流
                ftr = CMu*dS/LNS    !壁面上TLNX == 0  !Liao

                do kj = 2,4
                    vctr(kj) = YSBL(5,m)*FXSL_MX(kj,nf)+ftr*vctrT(kj)
                enddo

                PTAO(2:4,i) = vctr(2:4)
                
            endif
        enddo
    enddo
end subroutine Force2GFSI
