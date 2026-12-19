E_Int bestFound = 1;
E_Int inddummy = -1;  // a laisser a -1 absolument...pour K_METRIC::compVolOfStructCell3D
if (found > 0)
{      
  foundSav = 1;
  // determination du cellN de la cellule d'interpolation
  if (tmpType == 2 || tmpType == 3 || tmpType == 5 || tmpType == 44)
  {
    firstCorner = tmpIndi[0]; 
    // calcul de cellvol
    K_METRIC::compVolOfStructCell3D(
      ni, nj, nk, inddummy, firstCorner,
      oneField.begin(posx0), oneField.begin(posy0), oneField.begin(posz0),
      vol);
    if (penalty == 1 && isBorder == 1) vol += 1.e3;
    if (vol < best+K_CONST::E_GEOM_CUTOFF) 
    {
      if ( isExtrapolation == 1 ) //si plusieurs donneurs par extrapolation possibles : extrap du plus proche
      {
        E_Float sumCf = 0.;
        for (E_Int nocf = 0; nocf < tmpCf.getSize(); nocf++)
          sumCf += K_FUNC::E_abs(tmpCf[nocf]);

        //calcul position extrapolee
        E_Float x_ext=0;E_Float y_ext=0;E_Float z_ext=0;
        E_Float* xD = oneField.begin(posx0);
        E_Float* yD = oneField.begin(posy0);
        E_Float* zD = oneField.begin(posz0);
        E_Int indxyz= tmpIndi[0];
        if (tmpType == 2)
         {
           x_ext +=tmpCf[0]*xD[indxyz            ];
           x_ext +=tmpCf[1]*xD[indxyz +1         ];
           x_ext +=tmpCf[2]*xD[indxyz   +ni      ];
           x_ext +=tmpCf[3]*xD[indxyz +1+ni      ];
           x_ext +=tmpCf[4]*xD[indxyz       +ninj];
           x_ext +=tmpCf[5]*xD[indxyz +1    +ninj];
           x_ext +=tmpCf[6]*xD[indxyz   +ni +ninj];
           x_ext +=tmpCf[7]*xD[indxyz +1+ni +ninj];

           y_ext +=tmpCf[0]*yD[indxyz            ];
           y_ext +=tmpCf[1]*yD[indxyz +1         ];
           y_ext +=tmpCf[2]*yD[indxyz   +ni      ];
           y_ext +=tmpCf[3]*yD[indxyz +1+ni      ];
           y_ext +=tmpCf[4]*yD[indxyz       +ninj];
           y_ext +=tmpCf[5]*yD[indxyz +1    +ninj];
           y_ext +=tmpCf[6]*yD[indxyz   +ni +ninj];
           y_ext +=tmpCf[7]*yD[indxyz +1+ni +ninj];

           z_ext +=tmpCf[0]*zD[indxyz            ];
           z_ext +=tmpCf[1]*zD[indxyz +1         ];
           z_ext +=tmpCf[2]*zD[indxyz   +ni      ];
           z_ext +=tmpCf[3]*zD[indxyz +1+ni      ];
           z_ext +=tmpCf[4]*zD[indxyz       +ninj];
           z_ext +=tmpCf[5]*zD[indxyz +1    +ninj];
           z_ext +=tmpCf[6]*zD[indxyz   +ni +ninj];
           z_ext +=tmpCf[7]*zD[indxyz +1+ni +ninj];
         }
        else if (tmpType == 3)
         {
          for (E_Int kk=0; kk<3; kk++)
            for (E_Int jj=0; jj<3; jj++)
              for (E_Int ii=0; ii<3; ii++)
              {
               E_Int indD = indxyz + ii +jj*ni + kk*ninj;

               x_ext += tmpCf[ii]*tmpCf[jj+3]*tmpCf[kk+6]*xD[indD];
               y_ext += tmpCf[ii]*tmpCf[jj+3]*tmpCf[kk+6]*yD[indD];
               z_ext += tmpCf[ii]*tmpCf[jj+3]*tmpCf[kk+6]*zD[indD];
              }
         }
        else if (tmpType == 44)
         {
          for (E_Int kk=0; kk<4; kk++)
            for (E_Int jj=0; jj<4; jj++)
              for (E_Int ii=0; ii<4; ii++)
              {
               E_Int indD = indxyz + ii +jj*ni + kk*ninj;

               x_ext += tmpCf[ii]*tmpCf[ jj+4]*tmpCf[ kk+8]*xD[indD];
               y_ext += tmpCf[ii]*tmpCf[ jj+4]*tmpCf[ kk+8]*yD[indD];
               z_ext += tmpCf[ii]*tmpCf[ jj+4]*tmpCf[ kk+8]*zD[indD];
              }
         }
        else if (tmpType == 5)
         {
          for (E_Int kk=0; kk<5; kk++)
            for (E_Int jj=0; jj<5; jj++)
              for (E_Int ii=0; ii<5; ii++)
              {
               E_Int indD = indxyz + ii +jj*ni + kk*ninj;

               x_ext += tmpCf[ ii]*tmpCf[ jj+5]*tmpCf[ kk+10]*xD[indD];
               y_ext += tmpCf[ ii]*tmpCf[ jj+5]*tmpCf[ kk+10]*yD[indD];
               z_ext += tmpCf[ ii]*tmpCf[ jj+5]*tmpCf[ kk+10]*zD[indD];
              }
         }
        E_Float dist = sqrt( (x_ext -x)*(x_ext -x) +(y_ext -y)*(y_ext -y) +(z_ext -z)*(z_ext -z));
        //if ( sumCf < sumCoefMin ) {sumCoefMin = sumCf; distMin =dist;}
        if ( sumCf -  K_CONST::E_CUTOFF  <= sumCoefMin && dist < distMin) {sumCoefMin = sumCf; distMin =dist;} //on ajoute tolerence, car sinon test bruite par roundoff
        else bestFound = 0;

        //printf("verif: dist %g , xyz: %g %g %g %g %g %g , DeltasumCf: %g, bestFound: %d \n",dist,  x_ext, x, y_ext, y, z_ext, z,  sumCf-sumCoefMin, bestFound);
      }

      if ( bestFound == 1)
      {
        best = vol;
        type = tmpType;
        donorIndices[0] = tmpIndi[0];
        for (E_Int nocf = 0; nocf < tmpCf.getSize(); nocf++)
          donorCoefs[nocf] = tmpCf[nocf];
        noblk = noz+1;
      }
    }
  }//types 2, 3 et 5

  else if (tmpType == 4) 
  {
    if (meshtype == 1) 
    {
      //printf("getInterpolationCell: interpolation type 4 not implemented for structured donor zones.\n"); 
      return -1;
    }        
    noei = tmpIndi[0];      
    k6compvoloftetracell_(oneField.getSize(), 
                          (*cnloc)(noei,1)-1, (*cnloc)(noei,2)-1, (*cnloc)(noei,3)-1, (*cnloc)(noei,4)-1, 
                          oneField.begin(posx0), oneField.begin(posy0),oneField.begin(posz0), vol);
    if (penalty == 1 && isBorder == 1) vol += 1.e3;
    if (vol < best+K_CONST::E_GEOM_CUTOFF) 
    {
      if ( isExtrapolation == 1 )//si plusieurs donneurs par extrapolation possibles : extrap du plus proche
      {
        E_Float sumCf = 0.;
        for (E_Int nocf = 0; nocf < tmpCf.getSize(); nocf++)
          sumCf += K_FUNC::E_abs(tmpCf[nocf]);
        if ( sumCf < sumCoefMin ) sumCoefMin = sumCf; 
        else bestFound = 0;
      }
      if (bestFound == 1)
      {
        best = vol;
        type = tmpType;
        donorIndices[0] = tmpIndi[0];
        for (E_Int nocf = 0; nocf < tmpCf.getSize(); nocf++)
          donorCoefs[nocf] = tmpCf[nocf];
        noblk = noz+1;          
      }
    }
  }
  else if (tmpType == 22) // type 2 en 2D
  {
    firstCorner = tmpIndi[0]; 
    // calcul de cellvol
    K_METRIC::compVolOfStructCell2D(
      ni, nj, -1, firstCorner,
      oneField.begin(posx0),oneField.begin(posy0), oneField.begin(posz0),
      vol);
    if (penalty == 1 && isBorder == 1) vol += 1.e3;
    if (vol < best+K_CONST::E_GEOM_CUTOFF) 
    {
      if ( isExtrapolation == 1 )//si plusieurs donneurs par extrapolation possibles : extrap du plus proche
      {
        E_Float sumCf = 0.;
        for (E_Int nocf = 0; nocf < 4; nocf++)
          sumCf += K_FUNC::E_abs(tmpCf[nocf]);

        //calcul position extrapolee
        E_Float x_ext=0;E_Float y_ext=0;E_Float z_ext=0;
        E_Float* xD = oneField.begin(posx0);
        E_Float* yD = oneField.begin(posy0);
        E_Float* zD = oneField.begin(posz0);
        E_Int indxyz = tmpIndi[0];

        x_ext +=tmpCf[0]*xD[indxyz       ];
        x_ext +=tmpCf[1]*xD[indxyz +1    ];
        x_ext +=tmpCf[2]*xD[indxyz   +ni ];
        x_ext +=tmpCf[3]*xD[indxyz +1+ni ];

        y_ext +=tmpCf[0]*yD[indxyz       ];
        y_ext +=tmpCf[1]*yD[indxyz +1    ];
        y_ext +=tmpCf[2]*yD[indxyz   +ni ];
        y_ext +=tmpCf[3]*yD[indxyz +1+ni ];

        z_ext +=tmpCf[0]*zD[indxyz       ];
        z_ext +=tmpCf[1]*zD[indxyz +1    ];
        z_ext +=tmpCf[2]*zD[indxyz   +ni ];
        z_ext +=tmpCf[3]*zD[indxyz +1+ni ];

        E_Float dist = sqrt( (x_ext -x)*(x_ext -x) +(y_ext -y)*(y_ext -y) +(z_ext -z)*(z_ext -z));

        if ( sumCf -  K_CONST::E_CUTOFF  <= sumCoefMin && dist < distMin) {sumCoefMin = sumCf; distMin =dist;} //on ajoute tolerence, car sinon test bruite par roundoff
        else bestFound = 0;
      }

      if ( bestFound == 1)
      {
        best = vol;
        type = tmpType;
        donorIndices[0] = tmpIndi[0];
        //report des 8 coefs sur les 4 premiers sommets
        for (E_Int nocf = 0; nocf < 4; nocf++)
        {
          donorCoefs[nocf] = tmpCf[nocf]+tmpCf[nocf+4];
          donorCoefs[nocf+4] = 0.;
        }
        noblk = noz+1;          
      }
    }
  }
  else 
  {
    printf("getInterpolationCell: invalid interpolation type.\n");
    return -2;
  }
}// found > 0

