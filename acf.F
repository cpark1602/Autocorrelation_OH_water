! chanbum.park@theochem.ruhr-uni-bochum.de

       do t=0,tcor !!this is the lag time that we print for the correlation
          mtm01=0.d0
          m0m01=0.d0
          mtm02=0.d0
          m0m02=0.d0
          do t0=0,t0max !! this zero time vary from 0 to half of the total
steps
            do i=1,no  !! Loop of oxygen
              do j=0,1 !! Loop of hydrogen
                oh(1:3)=xh(2*i-j,t0,1:3)-xo(i,t0,1:3)
                oh(1:3)=oh(1:3)-boxl(1:3)*anint(oh(1:3)/boxl(1:3))
                oh0=oh/sqrt(dot_product(oh,oh))
                oh(1:3)=xh(2*i-j,t0+t,1:3)-xo(i,t0+t,1:3)
                oh(1:3)=oh(1:3)-boxl(1:3)*anint(oh(1:3)/boxl(1:3))
                oht=oh/sqrt(dot_product(oh,oh))
                ct=dot_product(oht,oh0)
                c0=dot_product(oh0,oh0)
                mtm01=mtm01+ct
                m0m01=m0m01+c0
                mtm02=mtm02+(3.d0*ct*ct-1.d0)*0.5d0
                m0m02=m0m02+(3.d0*c0*c0-1.d0)*0.5d0
              end do
            end do
          end do
          write(201,*)real(t,8)*dt,mtm01/m0m01
          write(202,*)real(t,8)*dt,mtm02/m0m02
        end do

