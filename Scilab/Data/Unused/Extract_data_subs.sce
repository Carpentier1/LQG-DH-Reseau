//  ----------------------------------------
// Extraction des donnees des sous-problemes
//  ----------------------------------------

// On calcule, a partir des donnees du probleme global apres
// elimination des variables h, les donnees propres a chaque
// sous-probleme par extraction

// Boucle sur les sous-problemes
// -----------------------------

Data_subs = list();
for ns=1:NLQG
    // Position du sous-probleme dans le probleme global
    nxf = 0;
    nuf = 0;
    nwdf = 0;
    nwef = 0;
    nphif = 0;
    for nss=1:ns
        nxf = nxf + nxss(nss);
        nuf = nuf + nuss(nss);
        nwdf = nwdf + nwdss(nss);
        nwef = nwef + nwess(nss);
        nphif = nphif + nphiss(nss);
    end
    nxi = nxf - nxss(ns) + 1;
    nui = nuf - nuss(ns) + 1;
    nwdi = nwdf - nwdss(ns) + 1;
    nwei = nwef - nwess(ns) + 1;
    nphii = nphif - nphiss(ns) + 1;
    // Taille du sous-probleme
    nxs = nxss(ns);
    nus = nuss(ns);
    nphis = nphiss(ns);
    nwds = nwdss(ns);
    nwes = nwess(ns);
    nws = nwds + nwes;
    // Donnees propres au sous-probleme
    // - etat initial
    xinis = xini(nxi:nxf);
    // - cout final
    MTs = MT(nxi:nxf,nxi:nxf);
    mTs = mT(nxi:nxf);
    dTs = dT / NLQG;
    // - liste des indices des bruits du sous-probleme
    indsw = [nwdi:nwdf (nwd+nwei):(nwd+nwef)];
    // - donnees propres aux classes de periodicite
    classe_s = list();
    for icl=1:Ncl
        // . recuperation des donnees de la classe
        Data = classe_c(icl);
        [Mtc,Ntc,Qtc,Rtc,mtc,ntc,qtc,ztc,dtc, ...
             Atc,Btc,Ctc,Wtc,ctc,Moy,Sig]= Get_data_classe_c(Data);
        // . cout instantane
        Mts = Mtc(nxi:nxf,nxi:nxf);
        Nts = Ntc(nui:nuf,nui:nuf);
        Rts = Rtc(nphii:nphif,nphii:nphif);
        mts = mtc(nxi:nxf,:);
        nts = ntc(nui:nuf,:);
        qts = qtc(nphii:nphif,:);
        zts = ztc(indsw,:);
        dts = dtc / NLQG;
        // . dynamique
        Ats = Atc(nxi:nxf,nxi:nxf);
        Bts = Btc(nxi:nxf,nui:nuf);
        Cts = Ctc(nxi:nxf,nphii:nphif);
        Wts = Wtc(nxi:nxf,indsw);
        cts = ctc(nxi:nxf,:);
        // . bruit
        Moys = Moy([nwdi:nwdf (nwd+nwei):(nwd+nwef)]);
        Sigd = Sig(nwdi:nwdf,nwdi:nwdf);
        Zerd = zeros(nwef-nwei+1,nwdf-nwdi+1);
        Sige = Sig((nwd+nwei):(nwd+nwef),(nwd+nwei):(nwd+nwef));
        Zere = zeros(nwdf-nwdi+1,nwef-nwei+1);
        Sigs = [Sigd Zere ; Zerd Sige];
        // . ensemble des donnees de la classe
        classe_s($+1) = list(Mts,Nts,Rts,mts,nts,qts,zts,dts, ...
                             Ats,Bts,Cts,Wts,cts,Moys,Sigs);
    end
    // Stockage des donnees de l'ensemble des sous-problemes
    Data_subs($+1) = list(nxs,nus,nwds,nwes,nws,nphis, ...
                          xinis,MTs,mTs,dTs,classe_s);
end
// Donnees du probleme reseau
Data_subs($+1) = Qtc;

