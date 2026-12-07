### COPY OVER CONTENT FOR MKDOCS SITE ### 

mkdir -p ./snippets/representation ./snippets/dynamics

cp ../demo/representation/ODF-plot* snippets/representation/
cp ../demo/representation/rotation* snippets/representation/
cp ../demo/representation/caxes-to* snippets/representation/
cp ../demo/representation/ideal-st* snippets/representation/
cp ../demo/representation/IBOF.py   snippets/representation/
cp ../demo/representation/reduced*  snippets/representation/
cp ../demo/representation/tensorial-to-*  snippets/representation/
cp ../images/harmonic-expansion/a2-simple.png snippets/representation/

cp ../research/state-space/ice/state-space-empcorr.png      snippets/representation/
cp ../research/state-space/ice/state-space-ideal.png        snippets/representation/
cp ../research/state-space/ice/state-space-validation.png   snippets/representation/
cp ../research/state-space/ice/showcase-specfab.gif         snippets/representation/

cp ../demo/fabric-evolution/fabdyn-*.py                 snippets/dynamics/
cp ../demo/fabric-evolution/fabric-evolution*.gif       snippets/dynamics/
cp ../demo/regularization/regularization-animation.gif  snippets/dynamics/
cp ../demo/enhancement/*.py                             snippets/dynamics/

cp -r ../demo/deformation-kinematics  snippets/
cp -r ../demo/waveprop                snippets/
cp -r ../demo/lagrangian-parcel       snippets/
cp -r ../demo/steady-SSA-solver       snippets/
