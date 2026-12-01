function [Dsci,TDsci,Nclsci,Aclsci,TCsci,TDisci,TDfsci, ...
               classesci_o,Data_globsci_o]= ...
               Blocs_scission_o(D,TD,Ncl,Acl,TC,TDi,TDf, ...
                                   classe_o,coefsci)

// ----------------------------------------------------------------
// Modifications des donnees du probleme global original consistant
// a scinder les blocs temporels  initiaux en blocs plus petits. La
// taille du bloc doit etre un multiple du coefficient de scission.
// -------------------------------------------------------------- -

// Nombre de blocs apres scission
Dsci = D * coefsci;
// Correspondance entre anciens et nouveaux blocs
corbloc = zeros(D,coefsci);
dsci = 0;
for d=1:D
    for csci=1:coefsci
        dsci = dsci + 1;
        corbloc(d,csci) = dsci;
    end
end
// Duree des blocs apres scission
TDsci = zeros(1,Dsci);
dsci = 0;
for d=1:D
    for csci=1:coefsci
        dsci = dsci + 1;
        TDsci(dsci) = TD(d) / coefsci;
    end
end
// Nombre de classes de periodicite apres scission
Nclsci = Ncl * coefsci;
// Correspondance entre anciennes et nouvelles classes
corclas = zeros(Ncl,coefsci);
corclasinv = zeros(Nclsci,2)
iclsci = 0;
for icl=1:Ncl
    for csci=1:coefsci
        iclsci = iclsci + 1;
        corclas(icl,csci) = iclsci;
        corclasinv(iclsci,1) = icl;
        corclasinv(iclsci,2) = csci;
    end
end
// Affectation des blocs aux classes apres scission
Aclsci = zeros(1,Dsci);
dsci = 0;
for d=1:D
    icl = Acl(d);
    for csci=1:coefsci
        dsci = dsci + 1;
        Aclsci(dsci) = corclas(icl,csci);
    end
end
// Duree des blocs d'une meme classe apres scission
TCsci = zeros(1,Nclsci);
for iclsci=1:Nclsci
    Tclsci = 0;
    for dsci=1:Dsci
        if Aclsci(dsci)==iclsci then
            if Tclsci==0 then
                Tclsci = TDsci(dsci);
            else
                if Tclsci~=TDsci(dsci) then
                    disp('Blocs incompatoible length!');
                    pause
                end
            end
        end
    end
    TCsci(iclsci) = Tclsci;
end
// Instants initial et final des blocs apres scission
TDisci = zeros(Dsci,1);
TDfsci = zeros(Dsci,1);
t = 0;
for dsci=1:Dsci
    TDisci(dsci) = t +1;
    TDfsci(dsci) = t + TDsci(dsci);
    t = t + TDsci(dsci);
end
// Classes de periodicite apres scission
classesci_o = list();
for iclsci=1:Nclsci
    icl = corclasinv(iclsci,1);
    Data = classe_o(icl);
    [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
     ctd,Moyd,Sigd,cte,Moye,Sige] = Get_data_classe_o(Data);
    csci = corclasinv(iclsci,2);
    tisci = ((csci-1)*TCsci(iclsci)) + 1;
    tfsci = csci * TCsci(iclsci);
    mtosci = mto(:,tisci:tfsci);
    ntosci = nto(:,tisci:tfsci);
    qtosci = qto(:,tisci:tfsci);
    dtosci = dto(:,tisci:tfsci);
    ctdsci = ctd(:,tisci:tfsci);
    ctesci = cte(:,tisci:tfsci);
    classesci_o($+1) = list(Mto,Nto,Qto,Rto, ...
                            mtosci,ntosci,qtosci,dtosci, ...
                            Ato,Bto,Cto,ctdsci,Moyd,Sigd, ...
                            ctesci,Moye,Sige);
end

// Stockage des donnees du probleme global apres scission
Data_globsci_o = list(nx,nu,nh,nc,nwd,nwe,nw,nphi,nv, ...
                      xini,MT,mT,dT,classesci_o);

endfunction
