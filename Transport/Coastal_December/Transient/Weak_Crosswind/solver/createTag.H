// Hook after the standard fields are created. Only serial, static meshes are accepted.
if (Pstream::parRun() || mesh.dynamic() || phi.dimensions() != dimMass/dimTime)
{
    FatalErrorInFunction << "Requires serial static heated case with a mass flux" << exit(FatalError);
}
volScalarField tag
(
    IOobject("tag",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::AUTO_WRITE),
    mesh
);
mesh.setFluxRequired(tag.name());
tag.oldTime();
rho.oldTime();
const dimensionedScalar molecular("Dm",dimViscosity,1.5e-5);
const scalar cut=150.0;
const scalarField& volumes=mesh.V();
const label mouthi=mesh.boundaryMesh().findPatchID("mouth");
const label inleti=mesh.boundaryMesh().findPatchID("inlet");
const label outi=mesh.boundaryMesh().findPatchID("outlet");
if (min(mouthi,min(inleti,outi))<0) FatalErrorInFunction<<"Missing ports"<<exit(FatalError);
DynamicList<label> tap;
DynamicList<scalar> heights;
DynamicList<label> layer;
forAll(mesh.neighbour(),fi)
{
    const vector& cf=mesh.Cf()[fi];
    if (mag(cf.x()-cut)>1e-6) continue;
    if (mag(mag(mesh.Sf()[fi].x())/mesh.magSf()[fi]-1)>1.e-7)
        FatalErrorInFunction<<"Nonplanar cut"<<exit(FatalError);
    label bucket=-1;
    forAll(heights,k) if (mag(cf.z()-heights[k])<1.e-6) bucket=k;
    if (bucket<0)
    {
        bucket=heights.size();
        heights.append(cf.z());
    }
    tap.append(fi);
    layer.append(bucket);
}
if (tap.size()<50 || heights.size()<30) FatalErrorInFunction<<"Incomplete section"<<exit(FatalError);
OFstream samples(runTime.path()/("tagSeries-"+runTime.timeName()+".dat"));
samples.precision(15);
samples<<"# cut "<<cut<<" faces "<<tap.size()<<" bands "<<heights.size()<<nl;
samples<<"# t dt total upstream mouth inlet outlet exterior reversal min max airNet tMin tMax";
forAll(heights,i) samples<<" "<<heights[i];
samples<<endl;
