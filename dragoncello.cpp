/**
 * DRAGONCELLO
 * Daniele Gaggero, november 2015
 *
 */

#include "dragoncello.h"

#include <string>
#include <cmath>

using namespace std;
using namespace DRAGON;

DRAGONCELLO::DRAGONCELLO(int Z_, int A_) : Z(Z_), A(A_), species_id(1000 * Z + A) {
  cout << "I am the constructor " << endl;
}

void DRAGONCELLO::initGrids(void) {
  cout << "Creating grids..." << endl;
  
  buildXGrid();
  buildYGrid();
  buildZGrid();
  buildPGrid();
  initEmptyGrids();
}


void DRAGONCELLO::initBfield(void) {
  cout << "Initializing ordered B field..." << endl;

#ifdef USER_DEFINED_BFIELD
  cout << " *** user-defined B-field ***" << endl;
  for (int ix = 0; ix < nx; ++ix)
          for (int iy = 0; iy < ny; ++iy)
                  for (int iz = 0; iz < nz; ++iz) {
                           long int ind_sp = indexSpatial(ix,iy,iz);
                           double k0 = 2.*M_PI/(xmax-xmin); 
                           b_r[ind_sp] = 0.; //B_inf*exp(-z_vec[iz]/(Bscale_r/3.))/max(aTinyNumber,x_vec[ix]); //( B_inf + B_0*exp(- (z_vec[iz] / Bscale_r) ) )/ max(aTinyNumber,x_vec[ix]) ;
                           b_phi[ind_sp] = B_inf*( exp( -4.*(x_vec[ix]-1.5*X_1)*(x_vec[ix]-1.5*X_1)/(Bscale_r*Bscale_r) ) + exp( -4.*(x_vec[ix]-3.*X_1)*(x_vec[ix]-3.*X_1)/(Bscale_r*Bscale_r) ));//B_0*( 1. + sin(4.*k0*x_vec[ix]) )*exp(- (z_vec[iz] / Bscale_r) );
                           b_z[ind_sp] = B_0*exp( - x_vec[ix]/Bscale_r );
                           modB[ind_sp] = sqrt( b_r[ind_sp]*b_r[ind_sp] + b_phi[ind_sp]*b_phi[ind_sp] + b_z[ind_sp]*b_z[ind_sp] );
                           b_r[ind_sp] /= modB[ind_sp];
                           b_phi[ind_sp] /= modB[ind_sp];
                           b_z[ind_sp] /= modB[ind_sp];
                  }
#endif

#ifdef FARRAR_SIMPLE_2D
  cout << " *** Simplified Farrar-like B-field (axisymmetric: X-shaped halo + rings) ***" << endl;

  const double rcX = 4.8*kpc;
  const double rcD = 5.*kpc;
  const double rX = 3.*kpc;//2.9*kpc;
  const double R0 = 10.*kpc;
  const double R0H = 8.*kpc;
  const double Z0 = 1.*kpc;
  const double Z0H = 1.3*kpc;
  const double ThetaX0 = 49.*M_PI/180.;
  const double BX0 = 4.6; 
  const double BD0 = 4.; 
  const double BH0 = 1.; 

  double Bxx, Bdisk, Bhalo;
  double ThetaX, rp;

  for (int ix = 0; ix < nx; ++ix)
	  for (int iy = 0; iy < ny; ++iy)
		  for (int iz = 0; iz < nz; ++iz) {
			  
			  long int ind_sp = indexSpatial(ix,iy,iz);
			  
			  double r = x_vec[ix];
			  double z = z_vec[iz];
			  
			  //Bxx
			  if (r > rcX) {
				  rp = r-fabs(z)/tan(ThetaX0);
				  ThetaX = ThetaX0;
				  Bxx = BX0*exp(-rp/rX)*(rp/max(aTinyNumber,r));
			  }
			  else {
				  rp = r*rcX/(rcX+fabs(z)/tan(ThetaX0));
				  ThetaX = atan( (fabs(z)/max(0.1*aTinyNumber,r)) + (rcX/max(0.1*aTinyNumber,r))*tan(ThetaX0) );
				  Bxx = BX0*exp(-rp/rX)*pow(rp/max(aTinyNumber,r),2);
			  }
			  
			  //Bdisk
			  Bdisk = BD0*exp(-fabs(z)/Z0);
			  if (r > rcD) 
				  Bdisk *= exp(-(r-r_Sun)/R0);
			  
			  //Bhalo
			  if (fabs(z) < Z0H) { 
				  double Z1H = 0.2*kpc;
				  Bhalo = (BH0/(1.+pow((fabs(z)-Z0H)/Z1H,2)))*(r/R0H)*exp(1.-r/R0H);
			  }
			  else {
				  double Z1H = 0.4*kpc;
				  Bhalo = (BH0/(1.+pow((fabs(z)-Z0H)/Z1H,2)))*(r/R0H)*exp(1.-r/R0H);
			  }
			  
			  // B_r should change sign at z < 0 in order to have "X shape"
			  if (z<0)
			  {
			  	  b_r[ind_sp] =  - Bxx*cos(ThetaX);				  
			  }
		  	  else
			  {
			  	  b_r[ind_sp] =  Bxx*cos(ThetaX);				  
			  }
			  b_z[ind_sp] = Bxx*sin(ThetaX);
			  b_phi[ind_sp] = Bhalo + Bdisk;

			  b_r[ind_sp]   *= microgauss;
			  b_phi[ind_sp] *= microgauss;
			  b_z[ind_sp]   *= microgauss;

			  // |B| shouldn't go to zero anywhere... (B_inf ~ 0.01*nanogauss)
			  modB[ind_sp] = sqrt( b_r[ind_sp]*b_r[ind_sp] + b_phi[ind_sp]*b_phi[ind_sp] + b_z[ind_sp]*b_z[ind_sp] ) + 0.01*B_inf;
			  
			  if (z_vec[iz] == 0) {
				  cout << x_vec[ix]/kpc << "\t" << y_vec[iy]/kpc << "\t" << z_vec[iz]/kpc << "\t" << " br =  " << b_r[ind_sp] << " bz =  " << b_z[ind_sp] << endl;
				  cout << rp << "\t" << ThetaX << "\t" << Bxx << endl;
			  }
			  
			  if (modB[ind_sp] == 0)
				  cout << "WARNING" << endl;
			  
			  b_r[ind_sp] /= modB[ind_sp];
			  b_phi[ind_sp] /= modB[ind_sp];
			  b_z[ind_sp] /= modB[ind_sp];
		  }
#endif
}

void DRAGONCELLO::initBfield_cartesian(void) {
  cout << "Initializing ordered B field..." << endl;

#ifdef USER_DEFINED_BFIELD
  for (int ix = 0; ix < nx; ++ix)
          for (int iy = 0; iy < ny; ++iy)
                  for (int iz = 0; iz < nz; ++iz) {
                           long int ind_sp = indexSpatial(ix,iy,iz); 
                           b_x[ind_sp] = 0. ; //0.2*B_0*(1. + fabs(z_vec[iz])/10.);
                           b_y[ind_sp] = 0. ; //0.2*B_0*(1. + fabs(z_vec[iz])/10.);
                           b_z[ind_sp] = B_0 ; //B_inf + B_0*exp( - 0.5 * (x_vec[ix]*x_vec[ix]) / (Bscale_r*Bscale_r) );
                           modB[ind_sp] = sqrt( b_x[ind_sp]*b_x[ind_sp] + b_y[ind_sp]*b_y[ind_sp] + b_z[ind_sp]*b_z[ind_sp] );
                           b_x[ind_sp] /= modB[ind_sp];
                           b_y[ind_sp] /= modB[ind_sp];
                           b_z[ind_sp] /= modB[ind_sp];
                  }
#endif

}


void DRAGONCELLO::initSource(void) {
   cout << "Initializing source term..." << endl;
  
   double sourceProfile = 0.;
   double injSpectrum = 0.;
  
      
   for (int ix = 0; ix < nx; ++ix)
      for (int iy = 0; iy < ny; ++iy)
	 for (int iz = 0; iz < nz; ++iz) {
	    for (int ip = 0; ip < np; ++ip) {

	       sourceProfile = 1.;
	       double sigma = 0.3*kpc;
				  
#ifdef PROVA
	       sourceProfile = exp( -(z_vec[iz]*z_vec[iz]) / (sigma*sigma) );
               //sourceProfile *= pow( (p_vec[ip]/reference_rigidity) , -2.3 );
               sourceProfile *= pow( x_vec[ix]/r_Sun , 1.9 )*exp( -5.00*(x_vec[ix]-r_Sun)/r_Sun - fabs(z_vec[iz])/sigma );
#endif				  


#ifdef GREEN_FUNCTION
               //double sigma = 0.25*kpc; //min(deltax,deltaz)/2.; //0.1*kpc;
               double kR = 2.*M_PI/(xmax-xmin);
               double alpha0 = M_PI/4.;
               //sourceProfile = ( 1. + sin(4.*kR*x_vec[ix]+alpha0) )*exp(-(0.5*z_vec[iz]*z_vec[iz]));
               sourceProfile = ( 1./(SIGMA_0*SIGMA_0*2.* M_PI) ) * exp( -( pow( (x_vec[ix] - X_0), 2.) + pow( (z_vec[iz] - Z_0), 2.) ) / ( 2.*SIGMA_0*SIGMA_0 )  );
               //sourceProfile += ( 1./(sigma*sigma*2.* M_PI) ) * exp( -( pow( (x_vec[ix] - X_1), 2.) + pow( (z_vec[iz] - Z_1), 2.) ) / ( 2.*sigma*sigma )  );
#endif				  

#ifdef PICARD_TEST
               long int ind = index(ix,iy,iz,ip); 

               double kR = 0.5*M_PI/(xmax-xmin);
               double kH = M_PI/(zmax-zmin);
               double psi = cos(kR*x_vec[ix])*cos(kH*z_vec[iz]);
               double dpsidr = - kR*sin(kR*x_vec[ix])*cos(kH*z_vec[iz]);
               double dpsidz = - kH*cos(kR*x_vec[ix])*sin(kH*z_vec[iz]); 
               double d2psidrdz = kR*kH*sin(kR*x_vec[ix])*sin(kH*z_vec[iz]); 

	       sourceProfile = ( kR*kR*D_rr[ind] + kH*kH*D_zz[ind] )*psi - 2.*D_rz[ind]*d2psidrdz  
                               - u_r[ind]*dpsidr - u_z[ind]*dpsidz ;
#endif		
				  
	       injSpectrum = pow( p_vec[ip]/p_ref, injSlope);
	       sourceTerm[index(ix,iy,iz,ip)] = injSpectrum * sourceProfile;
				  
	    }
	}  
}

void DRAGONCELLO::initSource_cartesian(void) {
  cout << "Initializing source term..." << endl;
  
  double sourceProfile = 0.;
  double injSpectrum = 0.;
  
      
  for (int ix = 0; ix < nx; ++ix)
	  for (int iy = 0; iy < ny; ++iy)
		  for (int iz = 0; iz < nz; ++iz) {
			  
			  for (int ip = 0; ip < np; ++ip) {
				  

				  sourceProfile = 1.;
#ifdef GREEN_FUNCTION
				  double sigma = min(deltax,deltaz)/2.; //0.1*kpc;
				  sourceProfile = ( 1./(sigma*sigma*2.* M_PI) )  * exp( -( pow( (x_vec[ix] - X_0), 2.) + pow( (z_vec[iz] - Z_0), 2.) ) / ( 2.*sigma*sigma )  );
				  //sourceProfile += ( 1./(sigma*sigma*2.* M_PI) ) * exp( -( pow( (x_vec[ix] - X_1), 2.) + pow( (z_vec[iz] - Z_1), 2.) ) / ( 2.*sigma*sigma )  );
#endif				  

#ifdef PICARD_TEST
                                  long int ind = index(ix,iy,iz,ip); 

                                  double kR = 0.5*M_PI/(xmax-xmin);
                                  double kH = M_PI/(zmax-zmin);
                                  double psi = cos(kR*x_vec[ix])*cos(kH*z_vec[iz]);
                                  double dpsidr = - kR*sin(kR*x_vec[ix])*cos(kH*z_vec[iz]);
                                  double dpsidz = - kH*cos(kR*x_vec[ix])*sin(kH*z_vec[iz]); 
                                  double d2psidrdz = kR*kH*sin(kR*x_vec[ix])*sin(kH*z_vec[iz]); 

				  sourceProfile = ( kR*kR*D_rr[ind] + kH*kH*D_zz[ind] )*psi - 2.*D_rz[ind]*d2psidrdz  
                                                  - u_r[ind]*dpsidr - u_z[ind]*dpsidz ;

#endif				  

				  injSpectrum = 1.;   // sourceNormalization * pow(p_vec[ip] / p_ref, injSlope) * exp( -pminSource*pminSource / (p_vec[ip]*p_vec[ip]));
				  sourceTerm[index(ix,iy,iz,ip)] = injSpectrum * sourceProfile;
				  
			  }
			  
		  }  
}


void DRAGONCELLO::initSpatialDiffusion(void) {
  cout << "Initializing diffusion term..." << endl;
  
  double diffusionProfile = 0;
  double slope = 0;
  
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
          diffusionProfile = D0;
          slope = pow((p_vec[ip] / reference_rigidity), delta);
          double correction = (computeVelocity(p_vec[ip])/c_light);
          diffusionCoefficient[index(ix,iy,iz,ip)] = diffusionProfile * slope;
          diffusionCoefficient_xx[index(ix,iy,iz,ip)] = D0*slope;  //* diffusionProfile * slope;
          diffusionCoefficient_zz[index(ix,iy,iz,ip)] = Dzz*slope; // * slope; 
          if (ix==nx/2 && iz==nz/2 && ip%1==0)
        	  cout << "diffusion timescale at p = " <<  p_vec[ip]/GeV << ": " << zmax*zmax/diffusionCoefficient[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 

        }
}


void DRAGONCELLO::initAnisoSpatialDiffusion(void) {
  cout << "Initializing *ANISOTROPIC* diffusion term..." << endl;
  
  double diffusionProfile = 0;
  double slope_para = 0;
  double slope_perp = 0;
  
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz) {
        long int ind_sp = indexSpatial(ix,iy,iz); 
        for (int ip = 0; ip < np; ++ip) {
          long int ind_tot = index(ix,iy,iz,ip); 
          slope_para = pow((p_vec[ip] / reference_rigidity), delta_para);
          slope_perp = pow((p_vec[ip] / reference_rigidity), delta_perp);
          Dpara[ind_tot] = D0para*slope_para; 
          Dperp[ind_tot] = D0perp*slope_perp; 
          D_rr[ind_tot] = Dperp[ind_tot] + (Dpara[ind_tot]-Dperp[ind_tot])*b_r[ind_sp]*b_r[ind_sp]; 
          D_rz[ind_tot] = (Dpara[ind_tot]-Dperp[ind_tot])*b_r[ind_sp]*b_z[ind_sp]; 
          D_zz[ind_tot] = Dperp[ind_tot] + (Dpara[ind_tot]-Dperp[ind_tot])*b_z[ind_sp]*b_z[ind_sp]; 
          if (ix==nx/2 && iz==nz/2 && ip%1==0) {
        	  cout << "*PARALLEL* diffusion timescale at p = " <<  p_vec[ip]/GeV << ": " << zmax*zmax/Dpara[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 
        	  cout << "*PERPENDICULAR* diffusion timescale at p = " <<  p_vec[ip]/GeV << ": " << xmax*xmax/Dperp[index(ix,iy,iz,ip)]/Myr << " Myr " << endl;
        	  cout << "*PARALLEL* diffusion timescale across a bin at p = " <<  p_vec[ip]/GeV << ": " << deltaz*deltaz/Dpara[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 
        	  cout << "*PERPENDICULAR* diffusion timescale across a bin at p = " <<  p_vec[ip]/GeV << ": " << deltax*deltax/Dperp[index(ix,iy,iz,ip)]/Myr << " Myr " << endl;
          }
        }
      }
}

void DRAGONCELLO::initAnisoSpatialDiffusion_cartesian(void) {
  cout << "Initializing *ANISOTROPIC* diffusion term..." << endl;
  
  double diffusionProfile = 0;
  double slope_para = 0;
  double slope_perp = 0;
  
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz) {
        long int ind_sp = indexSpatial(ix,iy,iz); 
        for (int ip = 0; ip < np; ++ip) {
          long int ind = index(ix,iy,iz,ip); 
          slope_para = 1.;// pow((p_vec[ip] / reference_rigidity), delta_para);
          slope_perp = 1.;// pow((p_vec[ip] / reference_rigidity), delta_perp);
          Dpara[ind] = D0para*slope_para; 
          Dperp[ind] = D0perp*slope_perp; 
          D_xx[ind] = Dperp[ind] + (Dpara[ind]-Dperp[ind])*b_x[ind_sp]*b_x[ind_sp]; 
          D_xz[ind] = (Dpara[ind]-Dperp[ind])*b_x[ind_sp]*b_z[ind_sp]; 
          D_zz[ind] = Dperp[ind] + (Dpara[ind]-Dperp[ind])*b_z[ind_sp]*b_z[ind_sp]; 
          if (ix==nx/2 && iz==nz/2 && ip%1==0) {
        	  cout << "*PARALLEL* diffusion timescale at p = " <<  p_vec[ip]/GeV << ": " << zmax*zmax/Dpara[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 
        	  cout << "*PERPENDICULAR* diffusion timescale at p = " <<  p_vec[ip]/GeV << ": " << xmax*xmax/Dperp[index(ix,iy,iz,ip)]/Myr << " Myr " << endl;
        	  cout << "*PARALLEL* diffusion timescale across a bin at p = " <<  p_vec[ip]/GeV << ": " << deltaz*deltaz/Dpara[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 
        	  cout << "*PERPENDICULAR* diffusion timescale across a bin at p = " <<  p_vec[ip]/GeV << ": " << deltax*deltax/Dperp[index(ix,iy,iz,ip)]/Myr << " Myr " << endl;
          }
        }
      }
}

void DRAGONCELLO::initDriftLikeVelocities(void) {
  cout << "Initializing drift-like velocities..." << endl;
    
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
          long int ind = index(ix,iy,iz,ip); 
          long int ind_rup, ind_rdown, ind_zup, ind_zdown; 

          ind_rup = (ix < nx-1) ? index(ix+1,iy,iz,ip) : ind;
          ind_zup = (iz < nz-1) ? index(ix,iy,iz+1,ip) : ind;
          ind_rdown = (ix > 0) ? index(ix-1,iy,iz,ip) : ind;
          ind_zdown = (iz > 0) ? index(ix,iy,iz-1,ip) : ind;

          u_r[ind] = D_rr[ind]/max(aTinyNumber,x_vec[ix]) 
                     + (D_rr[ind_rup]-D_rr[ind_rdown])/(2.*deltaxCentral[ix])
                     + (D_rz[ind_zup]-D_rz[ind_zdown])/(2.*deltazCentral[iz]);            

          u_z[ind] = D_rz[ind]/max(aTinyNumber,x_vec[ix]) 
                     + (D_rz[ind_rup]-D_rz[ind_rdown])/(2.*deltaxCentral[ix])
                     + (D_zz[ind_zup]-D_zz[ind_zdown])/(2.*deltazCentral[iz]);            

        }
}

void DRAGONCELLO::initDriftLikeVelocities_cartesian(void) {
  cout << "Initializing drift-like velocities..." << endl;
    
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
          long int ind = index(ix,iy,iz,ip); 
          long int ind_xup, ind_xdown, ind_zup, ind_zdown; 

          ind_xup = (ix < nx-1) ? index(ix+1,iy,iz,ip) : ind;
          ind_zup = (iz < nz-1) ? index(ix,iy,iz+1,ip) : ind;
          ind_xdown = (ix > 0) ? index(ix-1,iy,iz,ip) : ind;
          ind_zdown = (iz > 0) ? index(ix,iy,iz-1,ip) : ind;

          u_x[ind] = (D_xx[ind_xup]-D_xx[ind_xdown])/(2.*deltaxCentral[ix])
                     + (D_xz[ind_zup]-D_xz[ind_zdown])/(2.*deltazCentral[iz]);            

          u_z[ind] = (D_zz[ind_zup]-D_zz[ind_zdown])/(2.*deltazCentral[iz])
                     + (D_xz[ind_xup]-D_xz[ind_xdown])/(2.*deltaxCentral[ix]);
            

        }
}


void DRAGONCELLO::initMomentumDiffusion(void) {
  cout << "Initializing reacceleration and energy loss term..." << endl;
  cout << "Dpp0 [erg2/s] = " << Dpp0 << endl;
  cout << "Dpp0 [GeV^2/s] = " << Dpp0/GeV/GeV << endl;
  
  double constantFactor = (4. / (3. * delta * (4. - pow2(delta)) * (4. - delta)));
  double value = 0.;
  
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
          
          //value = pow2(p_vec[ip]) * pow2(vA) / diffusionCoefficient[index(ix,iy,iz,ip)]; // check dimensions!
          reaccelerationCoefficient[index(ix,iy,iz,ip)] = Dpp0 * pow2(p_vec[ip]/p_ref);   //constantFactor * value;

#ifdef TEST_REALISTIC
          reaccelerationCoefficient[index(ix,iy,iz,ip)] = Dpp0 * pow2(p_vec[ip]/p_ref) / (diffusionCoefficient[index(ix,iy,iz,ip)]/D0);   //constantFactor * value;
#endif
          
          if (ix==nx/2 && iz==nz/2 && ip%10==0)
        	  cout << "reacc. timescale at p = " <<  p_vec[ip]/GeV << ": " << p_vec[ip]*p_vec[ip]/reaccelerationCoefficient[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 

          
        }
}


void DRAGONCELLO::initAnalyticalSolution(double whichTime) {
	cout << "Initializing diffusion term..." << endl;

	double diffusionProfile = 0;
	double slope = 0;
	
	double alpha = fabs(injSlope);

	for (int ix = 0; ix < nx; ++ix)
		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
				for (int ip = 0; ip < np; ++ip) {  

					analyticalSolution[index(ix,iy,iz,ip)] = 0.;
					
				}
}


void DRAGONCELLO::initEloss(void) {
  if (A > 0)
    cout << "Calculating Hadronic energy losses..." << endl;
  else
    cout << "Calculating Leptonic energy losses..." << endl;
  
  double value = 0.;
  
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
        	
          
          if (A>0) {
        	  value = hadronicElossNorm * gasDensity;
        	  energyLossTerm[index(ix,iy,iz,ip)] = 0.;//value*profile; //CHECK THE UNITS!!!
          } else {
              energyLossTerm[index(ix,iy,iz,ip)] = compute_synchrotron(ix,iy,iz,ip) + compute_InverseCompton(ix,iy,iz,ip); 
              energyLossTerm_CMB[index(ix,iy,iz,ip)] = compute_InverseCompton_CMB(ix,iy,iz,ip); 
              energyLossTerm_IR[index(ix,iy,iz,ip)] = compute_InverseCompton_IR(ix,iy,iz,ip);
              energyLossTerm_Optical[index(ix,iy,iz,ip)] = compute_InverseCompton_Optical(ix,iy,iz,ip);
              energyLossTerm_UV_I[index(ix,iy,iz,ip)] = compute_InverseCompton_UV_I(ix,iy,iz,ip);
              energyLossTerm_UV_II[index(ix,iy,iz,ip)] = compute_InverseCompton_UV_II(ix,iy,iz,ip);
              energyLossTerm_UV_III[index(ix,iy,iz,ip)] = compute_InverseCompton_UV_III(ix,iy,iz,ip);
          }
          
          if (ix==nx/2 && iz==nz/2 && ip%10==0)
        	  cout << "eloss timescale at p = " <<  p_vec[ip]/GeV << ": " << p_vec[ip]/energyLossTerm[index(ix,iy,iz,ip)]/Myr << " Myr " << endl; 
          
        }
}


double DRAGONCELLO::compute_synchrotron(int ix, int iy, int iz, int ip){
   
          double value = 0.;
          long int ind_sp = indexSpatial(ix,iy,iz);
          double E_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) );
 
          value = leptonicElossNorm_synchrotron * pow2(E_elec/GeV) * pow2(modB[ind_sp]/muG); // erg/s
          
          return value;

}

double DRAGONCELLO::compute_InverseCompton(int ix, int iy, int iz, int ip) {

         double value = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei)); 

         vector<double> isrf_spectrum;

         // TODO: implement components of ISRF (e.g., Table 3 of Evoli et al. JCAP 2017 -- arxiv:1607.07886)
         //       + option to use FITS files from Vernetto2016 

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         //--temperatures in K
         double T0cmb = 2.726;   // CMB component 
         double T0ir  = 33.1;    // IR component
         double T0opt = 313.1;   // Optic component
         double T0uv1 = 3249.3;  // UV I component
         double T0uv2 = 6150.4;  // UV II component
         double T0uv3 = 23209.0; // UV III component
         //--black-body profile normalizations
         double N0cmb = 1.;       // CMB component 
         double N0ir  = 4.5e-5;   // IR component 
         double N0opt = 1.2e-9;   // Optical component 
         double N0uv1 = 7.03e-13; // UV I component 
         double N0uv2 = 3.39e-14; // UV II component 
         double N0uv3 = 8.67e-17; // UV III component 

         for (int i=0; i < dim_Ei; i++) {
              
              double tot_spectrum0 = 0.;

              // CMB spectrum
              tot_spectrum0 += N0cmb*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0cmb)) - 1. ) ; 

              // IR spectrum
              tot_spectrum0 += N0ir*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0ir)) - 1. );

              // Optical spectrum 
              tot_spectrum0 += N0opt*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0opt)) - 1. );

              // UV I spectrum 
              tot_spectrum0 += N0uv1*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv1)) - 1. );

              // UV II spectrum 
              tot_spectrum0 = N0uv2*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv2)) - 1. );

              // UV III spectrum 
              tot_spectrum0 += N0uv3*( 8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light) ) / ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv3)) - 1. );

              // total ISRF spectrum
              isrf_spectrum.push_back(tot_spectrum0);
 

         }

         double Ei_integral = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light)); 
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q)); 
             
            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;
             
             Ei_integral = isrf_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }


         value = 3.*sigma_thompson*c_light*Ei_integral; 

         return value;

}


double DRAGONCELLO::compute_InverseCompton_CMB(int ix, int iy, int iz, int ip) {

         double value_cmb = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> cmb_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // CMB component 
         double T0cmb = 2.726; // temperature in K 
         double N0cmb = 1.;    // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double cmb_spectrum0 = 0.;

              cmb_spectrum0 = N0cmb*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              cmb_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0cmb)) - 1. );

              cmb_spectrum.push_back(cmb_spectrum0);

         }

         double Ei_integral_cmb = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_cmb = cmb_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_cmb = 3.*sigma_thompson*c_light*Ei_integral_cmb;

         return value_cmb;
}

double DRAGONCELLO::compute_InverseCompton_IR(int ix, int iy, int iz, int ip) {

         double value_ir = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> ir_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // IR component 
         double T0ir  = 33.1;   // temperature in K 
         double N0ir  = 4.5e-5; // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double ir_spectrum0 = 0.;

              ir_spectrum0 = N0ir*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              ir_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0ir)) - 1. );

              ir_spectrum.push_back(ir_spectrum0);

         }

         double Ei_integral_ir = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_ir = ir_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_ir = 3.*sigma_thompson*c_light*Ei_integral_ir;

         return value_ir;
}

double DRAGONCELLO::compute_InverseCompton_Optical(int ix, int iy, int iz, int ip) {

         double value_opt = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> opt_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // Optical component 
         double T0opt = 313.1;  // temperature in K 
         double N0opt = 1.2e-9; // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double opt_spectrum0 = 0.;

              opt_spectrum0 = N0opt*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              opt_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0opt)) - 1. );

              opt_spectrum.push_back(opt_spectrum0);

         }

         double Ei_integral_opt = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_opt = opt_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_opt = 3.*sigma_thompson*c_light*Ei_integral_opt;

         return value_opt;
}

double DRAGONCELLO::compute_InverseCompton_UV_I(int ix, int iy, int iz, int ip) {

         double value_uv1 = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> uv1_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // UV I component 
         double T0uv1 = 3249.3;   // temperatures in K 
         double N0uv1 = 7.03e-13; // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double uv1_spectrum0 = 0.;

              uv1_spectrum0 = N0uv1*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              uv1_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv1)) - 1. );

              uv1_spectrum.push_back(uv1_spectrum0);

         }

         double Ei_integral_uv1 = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_uv1 = uv1_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_uv1 = 3.*sigma_thompson*c_light*Ei_integral_uv1;

         return value_uv1;
}


double DRAGONCELLO::compute_InverseCompton_UV_II(int ix, int iy, int iz, int ip) {

         double value_uv2 = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> uv2_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // UV II component
         double T0uv2 = 6150.4;   // temperature in K 
         double N0uv2 = 3.39e-14; // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double uv2_spectrum0 = 0.;

              uv2_spectrum0 = N0uv2*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              uv2_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv2)) - 1. );

              uv2_spectrum.push_back(uv2_spectrum0);

         }

         double Ei_integral_uv2 = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_uv2 = uv2_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_uv2 = 3.*sigma_thompson*c_light*Ei_integral_uv2;

         return value_uv2;
}


double DRAGONCELLO::compute_InverseCompton_UV_III(int ix, int iy, int iz, int ip) {

         double value_uv3 = 0.;

         // build initial photon energy grid     
         vector<double> Ei_grid;                          // grid with initial photon energy for ISRF
         double Ei_min = 1.e10*h_planck;                  // minimum initial photon energy in the ISRF 
         double Ei_max = 1.e16*h_planck;                  // maximum initial photon energy in the ISRF
         double dim_Ei = 100;                             // dimension of the grid
         double delta_Ei = log(Ei_max/Ei_min)/(dim_Ei-1); // grid step
         for (int i=0; i < dim_Ei; i++) Ei_grid.push_back(exp(log(Ei_min) + i*delta_Ei));

         vector<double> uv3_spectrum;

         // Delahaye2010 model (superposition of 6 black-body distributions)
         // [from Table 3 of Evoli et al., JCAP 02, 015 (2017) ; arxiv:1607.07886]
         // UV III component
         double T0uv3 = 23209.0;  // temperature in K 
         double N0uv3 = 8.67e-17; // black-body profile normalization 

         for (int i=0; i < dim_Ei; i++) {

              double uv3_spectrum0 = 0.;

              uv3_spectrum0 = N0uv3*(8.*M_PI*pow2(exp(Ei_grid[i]))/pow3(h_planck*c_light));
              uv3_spectrum0 /= ( exp(exp(Ei_grid[i])/(k_boltzmann*T0uv3)) - 1. );

              uv3_spectrum.push_back(uv3_spectrum0);

         }

         double Ei_integral_uv3 = 0.;

         for (int i=0; i < dim_Ei; i++) {

            double gamma_elec = sqrt( pow2(p_vec[ip]) + pow2( mass_electron*pow2(c_light) ) ) / (mass_electron*pow2(c_light));
            double q_min = 1./(4.*gamma_elec);
            double q_max = 1.;
            double dim_q = 200;
            double delta_q = log(q_max/q_min)/(dim_q-1);
            vector<double> q_grid;
            for (int j; j < dim_q; j++) q_grid.push_back(exp(log(q_min) + j*delta_q));

            double Gamma_ei = 4.*gamma_elec*exp(Ei_grid[i])/(mass_electron*pow2(c_light));
            vector<double> F_q;
            for (int j; j < dim_q; j++) {

                double qq = exp(q_grid[j]);
                double term1 = ( (4.*pow2(gamma_elec)-Gamma_ei)*qq - 1. ) / pow3( 1. + Gamma_ei*qq );
                double term2 = 1. + 2*qq*(log(qq)-qq+0.5) + 0.5*(1.-qq)*pow2(Gamma_ei*qq)/(1.+Gamma_ei*qq);
                F_q.push_back(term1*term2);

             }

             double q_integral = 0.;
             for (int j; j < dim_q; j++) q_integral += F_q[j]*exp(q_grid[j])*delta_q;

             Ei_integral_uv3 = uv3_spectrum[i]*exp(Ei_grid[i])*q_integral*delta_Ei;

         }

         value_uv3 = 3.*sigma_thompson*c_light*Ei_integral_uv3;

         return value_uv3;
}



void DRAGONCELLO::dumpSpectra(void) {
  cout << "Dumping spectra ..." << endl;
  
  ofstream outfile;
  outfile.open("output/galaxy_spectra.txt");
  outfile << "#p [GeV]" << "   " << "N       " << "   " << "Source  " << "   " << "Dxx     " << "   " << "Dpp     " << endl;
  outfile << scientific << setprecision(2);
  for (int ip = 0; ip < np; ++ip) {
    outfile << p_vec[ip] / GeV << "   ";
    outfile << N[index(ixsun,0,izsun,ip)] << "   ";
    outfile << sourceTerm[index(ixsun,0,izsun,ip)] << "   ";
    outfile << diffusionCoefficient[index(ixsun,0,izsun,ip)] << "   ";
    outfile << reaccelerationCoefficient[index(ixsun,0,izsun,ip)] << "   ";
    outfile << energyLossTerm[index(ixsun,0,izsun,ip)] << endl;
  }
  outfile.close();
}


void DRAGONCELLO::dumpProfiles(void) {
  cout << "Dumping profiles ..." << endl;
  
  ofstream outfile;
  outfile.open("output/galaxy_profiles.txt");
  outfile << "#z [kpc] " << "   " << "N       " << "   " << "Source  " << "   " << "Dxx     " << "   " << "Dpp     " << endl;
  outfile << scientific << setprecision(2);
  for (int iz = 0; iz < nz; ++iz) {
    outfile << z_vec[iz] / kpc << "   ";
    outfile << N[index(ixsun,0,iz,10)] << "   ";
    outfile << sourceTerm[index(ixsun,0,iz,10)] << "   ";
    outfile << diffusionCoefficient[index(ixsun,0,iz,10)] << "   ";
    outfile << reaccelerationCoefficient[index(ixsun,0,iz,10)] << "   ";
    outfile << energyLossTerm[index(ixsun,0,iz,10)] << endl;
  }
  outfile.close();
}


void DRAGONCELLO::dumpProfiles2D(void) {
  cout << "Dumping r-z maps ..." << endl;
  
  ofstream outfile;
  outfile.open("output/2DAnisoMaps.txt");
  outfile << "#r" << "\t" << "z" << "\t" << "N" << "\n"; // "   " << "Source  " << "   " << "Dxx     " << "   " << "Dpp     " << endl;
  outfile << scientific << setprecision(2);
  for (int ix = 0; ix < nx; ++ix) 
	  for (int iz = 0; iz < nz; ++iz) {
		outfile << x_vec[ix] / kpc << "   ";
		outfile << z_vec[iz] / kpc << "   ";
		outfile << N[index(ix,0,iz,0)] * cm3 * GeV << "   ";
		outfile << sourceTerm[index(ix,0,iz,0)] << "   ";
		outfile << diffusionCoefficient[index(ix,0,iz,0)] << "   ";
		outfile << reaccelerationCoefficient[index(ix,0,iz,0)] << "   ";
		outfile << energyLossTerm[index(ix,0,iz,0)] << endl;
	  }
  outfile.close();
}


void DRAGONCELLO::initCN2D(void) {
	cout << "Calculating the CN coefficients..." << endl;

	int iy = 0;
	for (int ix = 0; ix < nx; ++ix)
		for (int iz = 0; iz < nz; ++iz)
			for (int ip = 0; ip < np; ++ip) {

				long int ind = index(ix,iy,iz,ip);

				double D = diffusionCoefficient[ind];
				double DzUp, DzDo, DrUp, DrDo;

				DzUp = (iz < nz-1) ? diffusionCoefficient[index(ix,iy,iz + 1,ip)] : D;
				DzDo = (iz > 0) ? diffusionCoefficient[index(ix,iy,iz - 1,ip)] : D;
				DrUp = (ix < nx - 1) ? diffusionCoefficient[index(ix + 1,iy,iz,ip)] : D;
				DrDo = (ix > 0) ? diffusionCoefficient[index(ix - 1,iy,iz,ip)] : D;
				
#ifdef TEST_DIFF
				D = diffusionCoefficient_zz[ind];
				DzUp = (iz < nz-1) ? diffusionCoefficient_zz[index(ix,iy,iz + 1,ip)] : D;
				DzDo = (iz > 0) ? diffusionCoefficient_zz[index(ix,iy,iz - 1,ip)] : D;
#endif				

				upperDiagonalZ.push_back((DzUp - DzDo) / (4. * deltazCentral[iz] * deltazCentral[iz]) + D / (deltazCentral[iz] * deltazUp[iz]));

				centralDiagonalZ.push_back(D / (deltazCentral[iz] * deltazUp[iz]) + D / (deltazDown[iz] * deltazCentral[iz]));

				lowerDiagonalZ.push_back(D / (deltazCentral[iz] * deltazDown[iz]) - (DzUp - DzDo) / (4. * deltazCentral[iz] * deltazCentral[iz]));

#ifdef TEST_DIFF
				D = diffusionCoefficient_xx[ind];
                DrUp = (ix < nx - 1) ? diffusionCoefficient_xx[index(ix + 1,iy,iz,ip)] : D;
                DrDo = (ix > 0) ? diffusionCoefficient_xx[index(ix - 1,iy,iz,ip)] : D;
#endif				
								
				upperDiagonalR.push_back(D / (deltaxCentral[ix] * deltaxUp[ix]) + 1./2. * (1./deltaxCentral[ix]) * (D / max(aTinyNumber, x_vec[ix])) +  (DrUp - DrDo) / (4. * deltaxCentral[ix] * deltaxCentral[ix])); //check D/r term

				centralDiagonalR.push_back( D / (deltaxCentral[ix] * deltaxUp[ix]) + D / (deltaxDown[ix] * deltaxCentral[ix]) );

				lowerDiagonalR.push_back(D / (deltaxCentral[ix] * deltaxDown[ix]) - 1./2. * (1./deltaxCentral[ix]) * (D / max(aTinyNumber, x_vec[ix])) - (DrUp - DrDo) / (4. * deltaxCentral[ix] * deltaxCentral[ix])); //check D/r term
	                
			}
}

void DRAGONCELLO::initCN2Daniso(void) {
	cout << "Calculating the CN coefficients for *ANISOTROPIC* case..." << endl;

	int iy = 0;
	for (int ix = 0; ix < nx; ++ix)
		for (int iz = 0; iz < nz; ++iz)
			for (int ip = 0; ip < np; ++ip) {

				long int ind = index(ix,iy,iz,ip);

				upperDiagonalR.push_back( D_rr[ind] / (deltaxUp[ix]*deltaxCentral[ix])
                                                          + u_r[ind]/(2.*deltaxCentral[ix]) );

				centralDiagonalR.push_back( 2. * D_rr[ind] / (deltaxUp[ix]*deltaxDown[ix]) );

				lowerDiagonalR.push_back( D_rr[ind] / (deltaxDown[ix]*deltaxCentral[ix]) 
                                                          - u_r[ind]/(2.*deltaxCentral[ix]) );

							
				upperDiagonalZ.push_back( D_zz[ind] / (deltazUp[iz]*deltazCentral[iz])
                                                          + u_z[ind]/(2.*deltazCentral[iz]) );

				centralDiagonalZ.push_back( 2. * D_zz[ind] / (deltazUp[iz]*deltazDown[iz]) );

				lowerDiagonalZ.push_back( D_zz[ind] / (deltazDown[iz]*deltazCentral[iz]) 
                                                          - u_z[ind]/(2.*deltazCentral[iz]) );
	                
			}
}

void DRAGONCELLO::initCN2Daniso_cartesian(void) {
	cout << "Calculating the CN coefficients for *ANISOTROPIC* case..." << endl;

	int iy = 0;
	for (int ix = 0; ix < nx; ++ix)
		for (int iz = 0; iz < nz; ++iz)
			for (int ip = 0; ip < np; ++ip) {

				long int ind = index(ix,iy,iz,ip);

				upperDiagonalX.push_back( D_xx[ind] / (deltaxUp[ix]*deltaxCentral[ix])
                                                          + u_x[ind]/(2.*deltaxCentral[ix]) );

				centralDiagonalX.push_back( 2. * D_xx[ind] / (deltaxUp[ix]*deltaxDown[ix]) );

				lowerDiagonalX.push_back( D_xx[ind] / (deltaxDown[ix]*deltaxCentral[ix]) 
                                                          - u_x[ind]/(2.*deltaxCentral[ix]) );

							
				upperDiagonalZ.push_back( D_zz[ind] / (deltazUp[iz]*deltazCentral[iz])
                                                          + u_z[ind]/(2.*deltazCentral[iz]) );

				centralDiagonalZ.push_back( 2. * D_zz[ind] / (deltazUp[iz]*deltazDown[iz]) );

				lowerDiagonalZ.push_back( D_zz[ind] / (deltazDown[iz]*deltazCentral[iz]) 
                                                          - u_z[ind]/(2.*deltazCentral[iz]) );
	                
			}
}


void DRAGONCELLO::initReacceleration2D(int Z, int A) {

  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {

          centralDiagonalDpp.push_back(0);
          upperDiagonalDpp.push_back(0);
          lowerDiagonalDpp.push_back(0);

        }

  cout << "Calculating the CN coefficients for Reacc..." << endl;

  for (int ix=0; ix<nx; ix++)
    for (int iy=0; iy<ny; iy++)
      for (int iz=0; iz<nz; iz++) {

        for (int ip=1; ip<np-1; ip++)  {

          long int ind = index(ix,iy,iz,ip);

          double deltapCentral = p_vec[ip+1] - p_vec[ip-1];
          double deltapUp      = p_vec[ip+1] - p_vec[ip];
          double deltapDown    = p_vec[ip] - p_vec[ip-1];

          //LUCA's scheme [forward]
          upperDiagonalDpp[ind]   =  2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapUp) ; //riac1
          centralDiagonalDpp[ind] = ( -(reaccelerationCoefficient[ind]-reaccelerationCoefficient[ind-1])/(deltapDown*deltapDown) + 2.*reaccelerationCoefficient[ind]/(deltapCentral)*(1./deltapUp + 1./deltapDown) +  2.*reaccelerationCoefficient[ind]/(p_vec[ip]*deltapDown) );
          lowerDiagonalDpp[ind]   = ( -(reaccelerationCoefficient[ind]-reaccelerationCoefficient[ind-1])/(deltapDown*deltapDown) + 2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapDown) + 2.*reaccelerationCoefficient[ind-1]/(p_vec[ip-1]*deltapDown) );
          
        }
        
        centralDiagonalDpp[index(ix,iy,iz,0)]= centralDiagonalDpp[index(ix,iy,iz,1)];
        upperDiagonalDpp[index(ix,iy,iz,0)]= upperDiagonalDpp[index(ix,iy,iz,1)];
        lowerDiagonalDpp[index(ix,iy,iz,0)]= lowerDiagonalDpp[index(ix,iy,iz,1)];

        centralDiagonalDpp[index(ix,iy,iz,np-1)] = 0.;//  centralDiagonalDpp[index(ix,iy,iz,np-2)];
        upperDiagonalDpp[index(ix,iy,iz,np-1)] = 0.;// upperDiagonalDpp[index(ix,iy,iz,np-2)];
        lowerDiagonalDpp[index(ix,iy,iz,np-1)] = 0.;// lowerDiagonalDpp[index(ix,iy,iz,np-2)];
        

      }
}


void DRAGONCELLO::initReacceleration2DCentral(int Z, int A) {

  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {

          centralDiagonalDpp.push_back(0);
          upperDiagonalDpp.push_back(0);
          lowerDiagonalDpp.push_back(0);

        }

  cout << "Calculating the CN coefficients for Reacc..." << endl;

  for (int ix=0; ix<nx-1; ix++)
    for (int iy=0; iy<ny; iy++)
      for (int iz=1; iz<nz-1; iz++) {

        for (int ip=1; ip<np-1; ip++)  {

          long int ind = index(ix,iy,iz,ip);

          double deltapCentral = p_vec[ip+1] - p_vec[ip-1];
          double deltapUp      = p_vec[ip+1] - p_vec[ip];
          double deltapDown    = p_vec[ip] - p_vec[ip-1];
          
          //central scheme
          lowerDiagonalDpp[ind]   =  2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapDown) 
        		  + 2.*reaccelerationCoefficient[ind-1]/(deltapCentral*p_vec[ip-1]) 
				  - (reaccelerationCoefficient[ind+1]-reaccelerationCoefficient[ind-1])/(deltapCentral*deltapCentral);

          centralDiagonalDpp[ind] = -2.*reaccelerationCoefficient[ind]/(deltapCentral) * ( 1./deltapUp + 1./deltapDown ) ;
          upperDiagonalDpp[ind]   =  2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapUp)   
        		  - 2.*reaccelerationCoefficient[ind+1]/(deltapCentral*p_vec[ip+1]) 
				  + (reaccelerationCoefficient[ind+1]-reaccelerationCoefficient[ind-1])/(deltapCentral*deltapCentral);

          
          //lower boundary condition
          if (ip==1)
        	  //centralDiagonalDpp[ind] += lowerDiagonalDpp[ind] * pow2(p_vec[0]/p_vec[1]);
        	  centralDiagonalDpp[ind] += lowerDiagonalDpp[ind] * pow2(p_vec[0]/p_vec[1]);

        }

      }
}

void DRAGONCELLO::initReacceleration2DForward(int Z, int A) {

  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {

          centralDiagonalDpp.push_back(0);
          upperDiagonalDpp.push_back(0);
          lowerDiagonalDpp.push_back(0);

        }

  cout << "Calculating the CN coefficients for Reacc..." << endl;

  for (int ix=0; ix<nx; ix++)
    for (int iy=0; iy<ny; iy++)
      for (int iz=0; iz<nz; iz++) {

        for (int ip=1; ip<np-1; ip++)  {

          long int ind = index(ix,iy,iz,ip);

          double deltapCentral = p_vec[ip+1] - p_vec[ip-1];
          double deltapUp      = p_vec[ip+1] - p_vec[ip];
          double deltapDown    = p_vec[ip] - p_vec[ip-1];

          //LUCA's scheme [forward]
          upperDiagonalDpp[ind]   =  2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapUp) ; //riac1
          centralDiagonalDpp[ind] = -( -(reaccelerationCoefficient[ind]-reaccelerationCoefficient[ind-1])/(deltapDown*deltapDown) 
        		  + 2.*reaccelerationCoefficient[ind]/(deltapCentral)*(1./deltapUp + 1./deltapDown) 
				  + 2.*reaccelerationCoefficient[ind]/(p_vec[ip]*deltapDown) );
          lowerDiagonalDpp[ind]   = ( -(reaccelerationCoefficient[ind]-reaccelerationCoefficient[ind-1])/(deltapDown*deltapDown) 
        		  + 2.*reaccelerationCoefficient[ind]/(deltapCentral*deltapDown) 
				  + 2.*reaccelerationCoefficient[ind-1]/(p_vec[ip-1]*deltapDown) );
          
          if (ip==1)
        	  //centralDiagonalDpp[ind] += lowerDiagonalDpp[ind] * pow2(p_vec[0]/p_vec[1]);
        	  centralDiagonalDpp[ind] += lowerDiagonalDpp[ind] * pow2(p_vec[0]/p_vec[1]);
          
        }
        
      }
}


void DRAGONCELLO::initEloss2D(int Z, int A) {

  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      for (int iz = 0; iz < nz; ++iz)
        for (int ip = 0; ip < np; ++ip) {
          centralDiagonalEloss.push_back(0);
          upperDiagonalEloss.push_back(0);
          lowerDiagonalEloss.push_back(0);
        }

  cout << "Calculating the CN coefficients for Elosses..." << endl;

  for (int ix=0; ix<nx; ix++)
    for (int iy=0; iy<ny; iy++)
      for (int iz=0; iz<nz; iz++) {

        for (int ip=0; ip<np-1; ip++)  {

          long int ind = index(ix,iy,iz,ip);

          double deltapCentral = p_vec[ip+1] - p_vec[ip-1];
          double deltapUp      = p_vec[ip+1] - p_vec[ip];

          centralDiagonalEloss[ind] = ( energyLossTerm[ind]/(deltapUp) );
          upperDiagonalEloss[ind]   = ( energyLossTerm[ind+1]/(deltapUp) );
          lowerDiagonalEloss[ind]   = (  0. );

        }

      }
}



