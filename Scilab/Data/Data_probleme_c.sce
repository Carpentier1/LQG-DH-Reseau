// --------------------------------------------------------------
// Donnees du probleme original apres elimination des commandes h
// --------------------------------------------------------------

// On calcule les donnees du probleme global apres
// elimination de la commande h en HD

classe_c = list();

// Boucles sur les classe de periodicite
for icl=1:Ncl
    // - recuperation des donnees de la classe
    Data = classe_o(icl);
    [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto,...
     ctd,Moyd,Sigd,cte,Moye,Sige] = Get_data_classe_o(Data);
    // - donnees de la classe apres elimination de h
    Mtc = Mto;
    Ntc = Nto;
    Qtc = Qto;
    Rtc = Rto;
    mtc = mto;
    ntc = nto - (Y'*qto);
    qtc = - qto;
    ztc = [ zeros(nx,TC(icl)) ; qto ];
    dtc = dto + diag(qto'*cte)';
    Atc = Ato;
    Btc = Bto - (Cto*Y);
    Ctc = - Cto;
    Wtc = [ eye(nx,nx) ; Cto' ]';
    ctc = ctd + (Cto*cte);
    Moy = [Moyd ; Moye ];
    Sig = [ [Sigd';zeros(nx,nc)']' ; [zeros(nc,nx)';Sige']' ];
    // - ensemble des donnees de la classe
    classe_c($+1) = list(Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
                         Atc,Btc,Ctc,Wtc,ctc,Moy,Sig);
end

// Stockage des donnees du probleme apres elimination de h
Data_global_c = list(nx,nu,nwd,nwe,nw,nphi,nv, ...
                     xini,MT,mT,dT,classe_c);
