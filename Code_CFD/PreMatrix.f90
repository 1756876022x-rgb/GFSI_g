

!计算预处理矩阵Gamma的逆矩阵,具体公式请对照博士论文
subroutine CalPreMatrix1(m,PreMatrix1)
    use MODULE_CFD
    implicit none
    integer, intent(in) :: m    !定义变量
    integer kj,kj2
    real*8 theta,theta2,phi,qStar,qStar2
    real*8 Mr2,c2,V2,PreMatrix1(5,5)


    !计算theta
    c2 = GAMMA_NS*YSBL(5,m)/YSBL(1,m)
    V2 = .yspfh. YSBL(2:4,m)
    Mr2 = dmin1(dble(1), dmax1(V2/c2, 3.*LLMHS*LLMHS, dble(0.001)))
    theta = Mr2/(1+(GAMMA_NS-1)*Mr2)    !中间变量
    theta = 1/theta/c2

    theta2 = (GAMMA_NS-1)*(theta-YSBL(1,m)/YSBL(5,m))
    phi = 1/(theta*c2-GAMMA_NS+1)
    qStar = (GAMMA_NS-1)*phi*(V2*YSBL(1,m)/YSBL(5,m)/2+theta*(c2/(GAMMA_NS-1)-V2/2)-1)    !中间变量
    qStar2 = phi*theta2*V2/2-phi+1    !中间变量


    PreMatrix1(1,1) = qStar
    do kj = 2,4
        PreMatrix1(1,kj) = (qStar-1)*YSBL(kj,m)
    enddo
    do kj = 2,4
        PreMatrix1(kj,1) = phi*theta2*YSBL(kj,m)
    enddo
    do kj = 2,4
        do kj2 = 2,4
            PreMatrix1(kj2,kj) = phi*theta2*YSBL(kj,m)*YSBL(kj2,m)
        enddo
        PreMatrix1(kj,kj) = PreMatrix1(kj,kj)+1
    enddo
    PreMatrix1(5,1) = -phi*theta2
    do kj = 2,4
        PreMatrix1(5,kj) = -phi*theta2*YSBL(kj,m)
    enddo

    PreMatrix1(1,5) = (phi/2+qStar/2-1)*V2
    do kj = 2,4
        PreMatrix1(kj,5) = qStar2*YSBL(kj,m)
    enddo
    PreMatrix1(5,5) = 1-qStar2
end subroutine CalPreMatrix1

