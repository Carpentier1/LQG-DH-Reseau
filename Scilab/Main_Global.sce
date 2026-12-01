// =========================================================
// Solution du probleme global LQG reseau en DH par Riccatti
// =========================================================

// On resoud le probleme global en utilisant la formulation
// obtenue apres avoir elimine les variables de commandes h
// (production HD) et phi (flux aux noeuds du reseau)

clear;

// ------------------
// Donnees generales
// -----------------

// Numero de fenetre graphique
numwin = 0;
// Mode accelere pour la simulation et l'affichage
//  -1 :    1000 scenarios de Monte carlo, pas de visualisation
//   0 :   10000 scenarios de Monte carlo
//   1 :  100000 scenarios de Monte carlo
//   2 : 1000000 scenarios de Monte carlo
modfast = -1;
// Generateur aleatoire
grand("setsd",123456789);
// Fonctions utiles
exec('Data/Get_data_global_o.sce');
exec('Data/Get_data_global_c.sce');
exec('Data/Get_data_global.sce');
exec('Data/Get_data_classe_o.sce');
exec('Data/Get_data_classe_c.sce');
exec('Data/Get_data_classe.sce');
exec('Data/Blocs_scission_o.sce');
exec('Riccatti_gene.sce');
exec('Simulation_time_MC.sce');
exec('Visualisation.sce');
exec('Simulation_time_Bellman.sce');

// -------------------------------------
// Donnees du probleme global LQG reseau
// -------------------------------------

// Parametres modificatifs des donnees
exec('Parametres.sce');
//Traitement du cas deterministe
//
// Le cas deterministe doit avoir ete traite avant
// les autres car le cout deterministe est stocke
// dans un fichier pour le calcul du ratio relatif
//
// On rappelle que les donnees du probleme ont ete
// ajustees de telle sorte que le cout  optimal du
// cas  deterministe (matrice de covariance nulle,
// cout final normal,  cout sur le reseau  normal)
// soit egal a 100.00.
rep = input('Was the deterministic case executed first (y/n)? ','string');
if rep~='y' then
    grandbruit = 0;
    printf('Deterministic case in progress...')
else
    printf('Requested case in progress...')
end

// Donnees du probleme original et eliminations
// - donnees du probleme original
exec('Data/Data_probleme_o.sce');
// - scission des blocs initiaux
//      1 : nombre de blocs inchangés
//      n : blocs initiaux scindes en n sous-blocs, avec
//          n diviseur du nombre de pas de temps du bloc
coefsci = 1;
// - scission proprement dite
[D,TD,Ncl,Acl,TC,TDi,TDf,classe_o,Data_glob_o]= ...
      Blocs_scission_o(D,TD,Ncl,Acl,TC,TDi,TDf,classe_o,coefsci);

// Eliminations des variables h et phi
// - donnees du probleme apres elimination de h
exec('Data/Data_probleme_c.sce');
// - donnees du probleme apres elimination de phi
exec('Data/Data_probleme.sce');

// -----------------------
// Resolution par Riccatti
// -----------------------

// Initialisation des fonctions de Bellman et des feedbacks u et v
Bquad = list();
Bline = list();
Bcons = list();
Feedu = list();
feedu =list();
Feedv = list();
feedv =list();
for t=1:T+1
    Bquad(t) = 0;
    Bline(t) = 0;
    Bcons(t) = 0;
end
for t=1:T
    Feedu(t) = 0;
    feedu(t) = 0;
    Feedv(t) = 0;
    feedv(t) = 0;
end
// Fonction de Bellman a l'instant final
P = MT;
p = mT;
r = dT;
Bquad(T+1) = P;
Bline(T+1) = p;
Bcons(T+1) = r;
// Recursion temporelle sur les blocs
for d=D:-1:1
    // - donnees propres au bloc
    icl = Acl(d);
    Data = classe(icl);
    [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
     At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
    // - recursion temporelle sur les pas de temps du bloc
    for h=TD(d):-1:1
        t = TDi(d) + h - 1;
        // . mise sous forme standard Riccati
        Ncheck = [ Nt zeros(nu,nv) ; zeros(nv,nu) Qt ];
        Scheck = zeros(nx,nu+nv);
        ncheck = [ nt ; qt ];
        Bcheck = [ Bt Ct ];
        // . calcul de Riccatti sur un pas de temps
        [Pnew,pnew,rnew,Gnew,gnew] = ...
              Riccatti_gene(Mt,Ncheck,Scheck, ...
                            mt(:,h),ncheck(:,h),zt(:,h),dt(:,h), ...
                            At,Bcheck,Wt,ct(:,h),Sig,P,p,r);
        // . formattage des resultats du feedback
        Unew = Gnew(1:nu,:);
        unew = gnew(1:nu);
        Vnew = Gnew(nu+1:nu+nv,:);
        vnew = gnew(nu+1:nu+nv);
        // . stockage des fonctions de Bellman et des feedbacks
        Bquad(t) = Pnew;
        Bline(t) = pnew;
        Bcons(t) = rnew;
        Feedu(t) = Unew;
        feedu(t) = unew;
        Feedv(t) = Vnew;
        feedv(t) = vnew;
        // . mise a jour pour le pas de temps a suivre
        P = Pnew;
        p = pnew;
        r = rnew;
    end
end
// Cout de Bellman a l'instant initial
costBel = (0.5*xini'*P*xini) + (p'*xini) + r;
printf('\nBellman optimal value : %.3f\n',costBel)

// Stockage ou chargement du cas deterministe
if grandbruit==0 then
    costDet = costBel;
    save('Res/CoutOptimalDeterministe.res',"costDet");
else
    if isfile('Res/CoutOptimalDeterministe.res') then
        load('Res/CoutOptimalDeterministe.res');
    else
        disp('First run the deterministic case...');
        pause
    end
end

// -----------------
// Simulation finale
// -----------------

// Simulation de type Monte carlo
//
// On effectue la simulation a l'aide des resultats  obtenus
// lors de la recursion de Riccatti : on enchaine les pas de
// temps  le long de scenarios de bruit, en  propageant d'un
// pas de temps a l'autre l'etat du systeme. Le calcul de la
// commande  optimale se fait en minimisant la somme du cout
// instantane  et du cout futur  donne par Bellman du pas de
// temps  suivant (typsim = 1),  ou en utilisant directement
// l'expression du feedback optimal (typsim = 0). Dans cette
// resolution  globale, ces 2 differents modes de simulation
// doivent donner les memes resultats

// - type de la simulation
typsim = 1;
// - parametres de Monte Carlo et affichage
if modfast==2 then
    Nsim = 1000001;
    Ninc = 100000;
    viewsim = 1;
elseif modfast==1 then
    Nsim = 100001;
    Ninc = 10000;
    viewsim = 1;
elseif modfast==0 then
    Nsim = 10001;
    Ninc = 1000;
    viewsim = 1;
else
    Nsim = 1001;
    Ninc = 100;
    viewsim = 0;
end
// - simulation proprement dite
[costSim,ectSim,listx,listu,listv,listw,trajc, ...
 listFU,listFu,listFV,listFv] = ...
         Simulation_time_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                            Feedu,feedu,Feedv,feedv, ...
                            T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);
// - affichage de l'intervalle de confiance 95% du cout
p95Sim = 1.96 * (ectSim/(sqrt(Nsim)));
printf('Monte Carlo simulation: %.3f +/- %.3f\n',costSim,p95Sim);

// Trajectoires des variables du probleme original
// - vecteur des moyennes des bruits
ctt = [];
for d=1:D
    icl = Acl(d);
    Data = classe_o(icl);
    [Mto,Nto,Qto,Rto,mto,nto,qto,dto,Ato,Bto,Cto, ...
     ctd,Moyd,Sigd,cte,Moye,Sige] = Get_data_classe_o(Data);
    ctt = [ ctt ; ctd' cte' ];
end
// - trajectoires des flux aux noeuds phi
listphi = list();
for t=1:T
    vt = listv(t);
    phit = Z *vt;
    listphi(t) = phit;
end
// - trajectoires des commandes HD h
listh = list();
for t=1:T
    ut = listu(t);
    wt = listw(t)
    wte = wt(nx+1:nx+nc,:)
    phit = listphi(t);
    cte = ctt(t,nx+1:nx+nc);
    listh(t) = diag(cte)*ones(nc,Nsim) + wte - phit -(Y*ut) ;
end

// Visualisation
[numwin] = Visualisation(numwin,viewsim,Nsim,Ninc,T, ...
                         listx,listu,listh,listphi,listv, ...
                         listw,trajc,ctt);
                         
// Simulation de type Bellman
//
// Les matrices et les vecteurs  definissant les 2 feedbacks u et v
// (listFU, listFu, listFV, listFv) sont calcules par la simulation
// de type Monte Carlo, independamment du nombre de trajectoires du
// bruit utilise par le calcul de Monte Carlo
[costSimBel]=Simulation_time_Bellman(listFU,listFu,listFV,listFv, ...
                                     T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);
// - affichage du cout
printf('Bellman simulation    : %.3f\n',costSimBel);

// ----------------------
// Stockage des resultats
// ----------------------

// Parametres modificatifs du probleme
bruitglob = grandbruit;
finalglob = grandfin;
netwkglob = grandres;
paramglob = [ bruitglob ; finalglob ; netwkglob ];
// Mode de simulation
modglob = modfast;
// Couts
costglob = [ costDet ; costBel ; costSimBel ; ...
             costSim ; costSim-p95Sim ; costSim+p95Sim ];
// Fonctions de Bellman
Bquadglob = Bquad;
Blineglob = Bline;
Bconsglob = Bcons;
// Feedbacks
Feeduglob = Feedu;
feeduglob = feedu;
Feedvglob = Feedv;
feedvglob = feedv;
save('Res/Global.res',"paramglob","modglob","costglob", ...
                      "Bquadglob","Blineglob","Bconsglob", ...
                      "Feeduglob","feeduglob","Feedvglob","feedvglob");

// ===========
// Fin du code
// ===========
