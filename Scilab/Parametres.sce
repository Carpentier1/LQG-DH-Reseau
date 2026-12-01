// Parametres modificatifs des donnees
// -----------------------------------

// Les donnees "normales" du probleme sont obtenues en
// mettant les 4 indicateurs ci-dessous à la valeur 2.
// Dans ce cas, les ecarts entre la decomposition avec
// prix deterministes  et avec prix stochasstique sont
// faibles. Pour accentuer  ces ecarts, on utilise les
// donnees suivantes :
//    - cout final faible
//    - cout des arcs fort
//    - cout des noeuds faible

// Type du bruit
//  = 0 : deterministe covariance (quasi) nulle
//    1 : bruit faible (covariance de base  x1)
//    2 : bruit normal (covariance de base  x4)
//    3 : bruit fort   (covariance de base x16)
//    4 : bruit trop   (covariance de base x25)
grandbruit = 2;

// Type de cout final
// = 1 : cout final faible
//   2 : cout final normal
//   3 : cout final fort
grandfin = 2;

// Type de cout sur les arcs et les noeuds du reseau
// = 1 : cout faible
//   2 : cout normal
//   3 : cout fort
grandarc = 2;
grandnoe = 2;
grandres = (grandarc*10) +  grandnoe;


// Affichage des parametres
printf('\n           ---------------------------------');
printf('\n           Parameters modifying problem data');
printf('\n           ---------------------------------');
if grandbruit==0 then
    printf('\n              - Deterministic case');
elseif grandbruit==1 then
    printf('\n              - Noise level low');
elseif grandbruit==2 then
    printf('\n              - Noise level normal');
elseif grandbruit==3 then
    printf('\n              - Noise level high');
elseif grandbruit==4 then
    printf('\n              - Noise level extreme');
else
    printf('\n              - Noise level normal');
end
//
if grandfin==1 then
    printf('\n              - Final cost  low');
elseif grandfin==2 then
    printf('\n              - Final cost  normal');
elseif grandfin==3 then
    printf('\n              - Final cost  high');
else
    printf('\n              - Final cost  normal');
end
//
if grandarc==1 then
    printf('\n              - Arc cost    low');
elseif grandarc==2 then
    printf('\n              - Arc cost    normal');
elseif grandarc==3 then
    printf('\n              - Arc cost    high');
else
    printf('\n              - Arc cost    normal');
end
//
if grandnoe==1 then
    printf('\n              - Node cost   low');
elseif grandnoe==2 then
    printf('\n              - Node cost   normal');
elseif grandnoe==3 then
    printf('\n              - Node cost   high');
else
    printf('\n              - Node cost   normal');
end
printf('\n           ---------------------------------\n');
