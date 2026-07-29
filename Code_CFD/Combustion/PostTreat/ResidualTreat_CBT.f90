
!后处理
subroutine ResidualTreat_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer kj
    real*8 time     !定义变量

    call cpu_time(time)
    time = (time-CLOCK_START)/JCZS

    !输出时间步数，定常计算只输出内迭代步数
    if(SSJBS == 0) then
        write(*,"(/5X,' ****** The pseudo timestep number:',I12)") XSJBS
    else
        write(*,"(/5X,' ****** The pseudo timestep number:',I12,' of real:',I12)") XSJBS,SSJBS
    endif

    !启用精度渐增则输出当前精度
    if(YFPZCG0 == 3 .or. YFPZCG0 == 4) then
        if(JDJZ /= 0)  write(*,*) '  JD     = ',YFPZCGJD + 1
    endif
    
    !启用马赫数渐增则输出当前来流马赫数
    if(MHSJZ /= 0) write(*,*) '  Ma_far = ',LLMHS

    !分别输出连续方程的平均残值（包含1范数和2范数），能量方程的平均残值以及两者的最大残值
    write(*,"(3X,'Aver. Rho=',E14.7,'; Norm. Rho=',E14.7,'; Aver. e=',E14.7)") PJCZ_RU1,PJCZ_RU2,PJCZ_E1
    write(*,"(3X,'Norm.  e =',E14.7,'; Max. Rho =',E14.7,'; Max. e =',E14.7)") PJCZ_E2,ZDCZ_RU,ZDCZ_E
    do kj = 1,ZFGS
        write(*,"(3X,'Norm.Rhoi =',E14.7,';Aver.Rhoi =',E14.7,'; Max.Rhoi=',E14.7)") PJCZ_ZF1(kj),PJCZ_ZF2(kj),ZDCZ_ZF(kj)
    end do

    if((NXJSLX0 < 10) .or. (NXJSLX0 > 100)) then					!Euler or Laminar flow
        write(3000,"(I7,5(2X,F13.6),2X,F14.1)") XSJBS,log10(PJCZ_RU1),log10(PJCZ_E1),log10(ZDCZ_RU),log10(ZDCZ_E),log10(ZDCZ_SYZF),time
    endif

    if((NXJSLX0 >= 20) .and. (NXJSLX0 < 30)) then				!SA model
	    write(*,"(3X,'Aver. SA =',E14.7,'; Norm. SA =',E14.7,'; Max. SA=',E14.7)") PJCZ_SA,PJCZ_SA2,ZDCZ_SA
        write(3000,"(I7,6(2X,F13.6),2X,F14.1)") XSJBS,log10(PJCZ_RU1),log10(PJCZ_E1),log10(PJCZ_SA), &
                                             log10(ZDCZ_RU),log10(ZDCZ_E),log10(ZDCZ_SA),time
    endif

    if((NXJSLX0 >= 30) .and. (NXJSLX0 < 40)) then				!KW model
	    write(*,"(3X,'Aver. K  =',E14.7,'; Norm. K  =',E14.7,'; Max. K =',E14.7)") PJCZ_K,PJCZ_K2,ZDCZ_K
	    write(*,"(3X,'Aver. W  =',E14.7,'; Norm. W  =',E14.7,'; Max. W =',E14.7)") PJCZ_W,PJCZ_W2,ZDCZ_W
        if(ZLMX_TL == 0) write(3000,"(I7,8(2X,F13.6),2X,F14.1)") XSJBS,log10(PJCZ_RU1),log10(PJCZ_E1),log10(PJCZ_K),log10(PJCZ_W), &
                                             log10(ZDCZ_RU),log10(ZDCZ_E),log10(ZDCZ_K),log10(ZDCZ_W),time

	    if(ZLMX_TL == 1) write(*,"(3X,'Aver. ReT=',E14.7,'; Norm. ReT=',E14.7,'; Max. ReT=',E13.6)") PJCZ_RE,PJCZ_RE2,ZDCZ_RE
	    if((ZLMX_TL == 1) .or. (ZLMX_TL == 2))  &
	    write(*,"(3X,'Aver. Gama=',E13.6,'; Norm. Gama=',E13.6,'; Max. Gama=',E12.5)") PJCZ_GAMA,PJCZ_GAMA2,ZDCZ_GAMA
        if(ZLMX_TL == 1) write(3000,"(I7,8(2X,F13.6),2X,F14.1)") XSJBS,log10(PJCZ_RU1),log10(PJCZ_E1),log10(PJCZ_K),log10(PJCZ_W), &
                                             log10(PJCZ_GAMA),log10(PJCZ_RE),log10(ZDCZ_RU),log10(ZDCZ_E),time
        if(ZLMX_TL == 2) write(3000,"(I7,8(2X,F13.6),2X,F14.1)") XSJBS,log10(PJCZ_RU1),log10(PJCZ_E1),log10(PJCZ_K),log10(PJCZ_W), &
                                             log10(PJCZ_GAMA),log10(ZDCZ_RU),log10(ZDCZ_E),log10(ZDCZ_GAMA),time
    endif

    if(iMin_Ru > 0) write(*,*) '   Density lower than preset value for ',iMin_Ru, ' times.'
    if(iMax_Ru > 0) write(*,*) '   Density higher than preset value for ',iMax_Ru, ' times.'
    if(iMin_P > 0) write(*,*) '   Pressure lower than preset value for ',iMin_P, ' times.'
    if(iMax_P > 0) write(*,*) '   Pressure higher than preset value for ',iMax_P, ' times.'
    !if(iLimit_RuP > 0) write(*,*) '   Limit reconstruction (dismiss negative values) for ',iLimit_RuP, ' times.'
    !if(iLimit_CFL > 0) write(*,*) '   CFL number larger than acceptable value for ',iLimit_CFL, ' times.'
    iMin_Ru = 0 ; iMax_Ru = 0 ; iMin_P = 0 ; iMax_P = 0 ; iLimit_RuP = 0 ; iLimit_CFL = 0

end subroutine ResidualTreat_CBT
