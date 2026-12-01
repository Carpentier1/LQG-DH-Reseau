// =======================================================================
// Solution du probleme global LQG reseau en DH par decomposition timebloc
// =======================================================================

// On resoud le probleme global en utilisant la formulation
// obtenue apres avoir elimine les variables de commandes h
// (production HD) et phi (flux aux noeuds du reseau), avec
// une decomposition temporelle par bloc

clear;

// ------------------
// Donnees generales
// -----------------

// Numero de fenetre graphique
numwin = 0;
// Mode accelere pour la simulation et l'affichage
//  -1 :    1000 scenarios de Monte carlo et pas de visualisation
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
exec('Fonction_intraday.sce');
exec('Riccatti_gene.sce');
exec('Recursion_bloc.sce');
exec('Simulation_bloc_MC.sce');
exec('Visualisation.sce');
exec('Simulation_time_Bellman.sce');

// -------------------------------------
// Donnees du probleme global LQG reseau
// -------------------------------------

// Parametres modificatifs des donnees
exec('Parametres.sce');
// Donnees du probleme initial et eliminations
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
// - donnees du probleme apres elimination de h
exec('Data/Data_probleme_c.sce');
// - donnees du probleme apres elimination de phi
exec('Data/Data_probleme.sce');

// -----------------------------------------
// Calcul des fonctions intraday par Riccati
// -----------------------------------------

[Param_intra] = Fonction_intraday(T,D,TD,Ncl,Acl,TC,TDi,TDf, ...
                                  nx,nu,nv,xini,MT,mT,dT,classe);

// -----------------------------
// Recursion de Bellman par bloc
// -----------------------------

[Bquad,Bline,Bcons,Feedn,feedn,costBel] = ...
                   Recursion_bloc(T,D,Acl,Param_intra,MT,mT,dT,xini);
printf('Bellman lower bound   : %.3f\n',costBel)

// -----------------
// Simulation finale
// -----------------

// Simulation de type Monte carlo
//
// On effectue la simulation a l'aide des fonctions de Bellman
// obtenues par la recursion de Bellman par bloc : on enchaine
// les blocs le long de scenarios de bruit, en resolvant  pour
// chacun des blocs l'equation de Riccatti sous  contrainte du
// bloc  initialisee au pas de temps final du bloc a l'aide de
// la fonction de Bellman du bloc suivant, ce qui fournit donc
// les commandes optimales pour les pas de temps du bloc.

// Le calcul de la commande  optimale se fait en minimisant la
// somme du cout instantane et du cout futur donne par Bellman
// (typsim = 1),  ou en utilisant  directement l'expression du
// feedback optimal (typsim = 0). Dans cette resolution, les 2
// modes de simulation sont possibles et identiques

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
    Nsim = 11;
    Ninc = 1;
    viewsim = 0;
end
// - simulation proprement dite
[costSim,ectSim,listx,listu,listv,listw,trajc, ...
 listFU,listFu,listFV,listFv] = ...
        Simulation_bloc_MC(typsim,Nsim,Ninc,Bquad,Bline,Bcons, ...
                           T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);
// - affichage de l'intervalle de confiance 95% du cout
p95Sim = 1.96 *(ectSim/(sqrt(Nsim)));
printf('\nMonte Carlo simulation: %.3f +/- %.3f\n',costSim,p95Sim);

// Trajectoires simulees pour le probleme original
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
    phit = Z * vt;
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
// bruit utilise
[costSimBel]=Simulation_time_Bellman(listFU,listFu,listFV,listFv, ...
                                     T,D,TD,Acl,nx,nu,nv,xini,MT,mT,dT,classe);
// - affichage du cout
printf('Bellman simulation    : %.3f\n',costSimBel);

// ----------------------
// Stockage des resultats
// ----------------------

// Parametres modificatifs du probleme
bruitbloc = grandbruit;
finalbloc = grandfin;
netwkbloc = grandres;
parambloc = [ bruitbloc ; finalbloc ; netwkbloc ];
// Type du bruit
bruitbloc = grandbruit;
// Type du bruit
modbloc = modfast;
// Couts
costbloc = [ costBel ; costSimBel ; ...
             costSim ; costSim-p95Sim ; costSim+p95Sim ];
// Fonctions de Bellman par bloc
Bquadbloc = Bquad;
Blinebloc = Bline;
Bconsbloc = Bcons;
// Feedbacks par bloc
Feednbloc = Feedn;
feednbloc = feedn;
save('Res/Timebloc.res',"parambloc","modbloc","costbloc", ...
                        "Bquadbloc","Blinebloc","Bconsbloc", ...
                        "Feednbloc","feednbloc");

// ---------------------------------------
// Comparaisons avec la resolution globale
// ---------------------------------------

if isfile('Res/Global.res') then
    // Resultats de la resolution globale
    load('Res/Global.res');
    bruitglob = paramglob(1);
    if bruitglob==bruitbloc then
        // Ecart entre resolution globale et decomposition
        //
        // La theorie  prevoit que la borne inferieure  fournie
        // par la recursion de Bellman sur les blocs et le cout
        // optimal du probleme  differe d'une quantite que l'on
        // sait calculer. On verifie ici ce calcul.
        Gap = 0.0; 
        for d=1:D
            icl = Acl(d)
            Data = classe(icl);
            [Mt,Nt,Qt,mt,nt,qt,zt,dt, ...
             At,Bt,Ct,Wt,ct,Moy,Sig] = Get_data_classe(Data);
            Data = Param_intra(icl);
            Bquadint = Data(7);
            for h=1:TD(d)
                t = TDi(d) + h - 1;
                Gap = Gap + ...
                      (0.5*trace(Sig*Wt'*(Bquadglob(t+1)-Bquadint(h+1))*Wt));
            end
        end
        // Ecart relatif avec le cout optimal du probleme
        //
        // Ce ratio represente le pourcentage d'incertitude
        // non explique par la methode de decomposition.
        costDet = costglob(1);
        costOpt = costglob(2);
        ratio = (costBel-costOpt) / (costOpt-costDet);
        printf('\n Gap on the Bellman values');
        printf('\n - Bellman lower bound: %.3f',costBel);
        printf('\n - Bellman simulation : %.3f',costSimBel);
        printf('\n - Observed gap       : %.3f',costSimBel-costBel);
        printf('\n - Theoretical gap    : %.3f\n',Gap);
        printf('\n - Bellman lower bound: %.3f',costBel);
        printf('\n - Optimal cost       : %.3f',costOpt);
        printf('\n - Relative ratio (%%) : %.2f\n',ratio*100);
        // Identite entre fonctions de Bellmans
        //
        // La theorie prevoit que les fonctions de Bellman fournies
        // par la resolution globale et les fonctions de Bellman de
        // la recursion sur les blocs ne different que par un terme
        // constant. On verifie ici cette identite.
        Gapquad = 0.0;
        Gapline = 0.0;
        for d=1:D
            t = TDi(d);
            Gapquad = Gapquad + norm(Bquadglob(t)-Bquadbloc(d));
            Gapline = Gapline + norm(Blineglob(t)-Blinebloc(d));
        end
        Gapquad = Gapquad + norm(Bquadglob(T+1)-Bquadbloc(D+1));
        Gapline = Gapline + norm(Blineglob(T+1)-Blinebloc(D+1));
        printf('\n Gaps on the Bellman functions');
        printf('\n - quadratic terms    : %f',Gapquad);
        printf('\n - linear    terms    : %f',Gapline);
    else
        disp('Noise incompatibility with global resolution');
    end
else
    disp('Global resolution results unavailable');
end

// ===========
// Fin du code
// ===========
