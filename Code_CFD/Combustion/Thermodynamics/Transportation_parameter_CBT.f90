!化学反应输运系数
    
    !计算粘性系数，热传导系数，主要参考王兰的文章，所有数据来自Chemikin
    !本部分计算计算结果均为有量纲量
    subroutine Viscosity_parameter_CBT(Qf,T,miu,K)    !注意T必须是有量纲的量
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    
    implicit none

    real*8 Qf(5+ZFGS)
    real*8 miu,K
    real* 8 T
    real*8 K_species(ZFGS),miu_species(ZFGS),X(ZFGS)     !组分热传导系数，组分粘性系数，组分摩尔分数
    real*8 ommega(ZFGS),phi(ZFGS)
    real*8 ZFMERS(ZFGS),sum_MERS                 !组分摩尔数
    real*8 temp_Cp(ZFGS)
    integer::i,j
    real*8 temp1,temp2

    
    !计算粘性系数******************************************************************
    !计算组分的摩尔分数
    do i=1,ZFGS
        ZFMERS(i)=Qf(i+5)/MERZL(i)
    enddo
    sum_MERS=sum(ZFMERS)
    X(1:ZFGS)=ZFMERS(1:ZFGS)/sum_MERS

    !计算各组分的粘性系数
    do i=1,ZFGS
        if(T<=0.d0) T=0.1d0*LLWD
        ommega(i)=1.147d0*(T/ZFLennard(i))**(-0.145d0)+(T/ZFLennard(i)+0.5d0)**(-2)
        miu_species(i)=2.6693e-6*sqrt(MERZL(i)*T)/(ZFPZZJ(i)*ZFPZZJ(i)*ommega(i))     !国际单位制下的结果
    enddo
    
    !计算Phi
    do i=1,ZFGS
        phi(i)=0.d0
        do j=1,ZFGS
            temp1=1.d0 + sqrt(miu_species(i)/miu_species(j)) * ( MERZL(j)/MERZL(i) )**(0.25d0)
            temp2=sqrt( 8.d0* (1.d0 + MERZL(i)/MERZL(j) ) )
            phi(i)=phi(i) + X(j)*temp1**2/temp2
        enddo
    enddo
    
    !计算整个粘性系数
    miu=0.d0
    do i=1,ZFGS
        miu=miu+X(i)*miu_species(i)/phi(i)
    enddo
    
    !粘性系数计算完成************************************************
    
    
    !计算热传导系数**************************************************
    do i=1,ZFGS
        call Cp_calc(i,T,temp_Cp(i))
    enddo
    !将Cp重新量纲化
    temp_Cp(1:ZFGS)=temp_Cp(1:ZFGS)*CKQTCS*TzGamma
    
    !计算各组分热传导系数
    do i=1,ZFGS
        K_species(i)=miu_species(i)*PSQTCS/MERZL(i) * (temp_Cp(i)*MERZL(i)/PSQTCS + 1.25d0)
    enddo
    
    !计算Phi
    do i=1,ZFGS
        phi(i)=0.d0
        do j=1,ZFGS
            temp1=1.d0 + sqrt(K_species(i)/K_species(j)) * ( MERZL(j)/MERZL(i) )**(0.25d0)
            temp2=sqrt( 8.d0* (1.d0 + MERZL(i)/MERZL(j) ) )
            phi(i)=phi(i) + X(j)*temp1**2/temp2
        enddo
    enddo
    
    !计算整个热传导系数
    K=0.d0
    do i=1,ZFGS
        K = K + X(i)*K_species(i)/phi(i)
    enddo
    
    !热传导系数计算完成**************************************************
    
    
    end subroutine Viscosity_parameter_CBT
    
    
    !计算组分方程的扩散系数
    subroutine Cal_ZF_tranportation(Qf,D,Cmu,Tmu)
    use MODULE_CFD
    use Module_CBT
    implicit none
    
    real*8 Qf(5+ZFGS)
    real*8 ZFMERS(ZFGS),sum_MERS                 !组分摩尔数,摩尔总数
    real*8 sum_ZLS                               !质量总数
    real*8 temp_Cp(ZFGS)
    integer::i,j
    real*8 D(ZFGS)
    real*8 Cmu,Tmu
    real*8 X(ZFGS),C(ZFGS)    !摩尔分数，质量分数
    real*8 :: Sc
    real*8, parameter :: Sct=0.5d0
    real*8, parameter :: Prt=0.9d0
    
    !计算摩尔分数和质量分数
    do i=1,ZFGS
        ZFMERS(i)=Qf(i+5)/MERZL(i)
    enddo
    sum_MERS=sum(ZFMERS)
    X(1:ZFGS)=ZFMERS(1:ZFGS)/sum_MERS
    
    sum_ZLS=sum(Qf(6:5+ZFGS))
    C(1:ZFGS)=Qf(6:5+ZFGS)/sum_ZLS
    
    !计算扩散系数
    if(NXJSLX >20)then
        !湍流计算
        do i=1,ZFGS
            if(ZFZL(i)/=0)then
                Sc=0.5d0
            else
                Sc=0.25d0
            endif
            
            if(dabs(X(i)-1.d0)<1.e-17)then
                D(i)=0.d0
            else
                D(i)= ( Cmu/(Qf(1)*Sc) + Tmu/(Qf(i)*Sct) ) * ( (1.d0-C(i)) / (1.d0-X(i)) )
            endif
            
        enddo
        
    else
        !层流计算
        do i=1,ZFGS
            if(ZFZL(i)/=0)then
                Sc=0.5d0
            else
                Sc=0.25d0
            endif

            if(dabs(X(i)-1.d0)<1.e-17)then
                D(i)=0.d0
            else
                D(i)=  Cmu/(Qf(1)*Sc)  * ( (1.d0-C(i)) / (1.d0-X(i)) )
            endif

        enddo
    endif


    end subroutine Cal_ZF_tranportation