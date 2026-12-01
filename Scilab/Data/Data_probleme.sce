// ----------------------------------------------------------------
// Donnees du probleme original apres elimination des commandes phi
// ----------------------------------------------------------------

// On calcule les donnees du probleme global apres
// elimination des commandes de flux aux noeuds

classe = list();

// Boucles sur les classe de periodicite
for icl=1:Ncl
    // - recuperation des donnees de la classe
    Data = classe_c(icl);
    [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
     Atc,Btc,Ctc,Wtc,ctc,Moy,Sig] = Get_data_classe_c(Data);
    // - donnees de la classe apres elimination de phi
    Mt = Mtc;
    Nt = Ntc;
    Qt = Qtc + (Z'*Rtc*Z);
    mt = mtc;
    nt = ntc;
    qt = Z' * qtc;
    zt = ztc;
    dt = dtc;
    At = Atc;
    Bt = Btc;
    Ct = Ctc * Z;
    Wt = Wtc;
    ct = ctc;
    // - ensemble des donnees de la classe
    classe($+1) = list(Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
                       At,Bt,Ct,Wt,ct,Moy,Sig);
end

// Stockage des donnees du probleme apres elimination de phi
Data_global = list(nx,nu,nwd,nwe,nw,nv, ...
                   xini,MT,mT,dT,classe);
