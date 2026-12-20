// Passive mass fraction driven by the final PIMPLE density and face flux.
{
    const volScalarField diffusivity("tagCoefficient",rho*(molecular+turbulence->nut()/0.7));
    for (label correction=0; correction<2; ++correction)
    {
        fvScalarMatrix transport
        (
            fvm::ddt(rho,tag) + fvm::div(phi,tag) - fvm::laplacian(diffusivity,tag)
        );
        transport.solve();
        if (correction==1)
        {
            const surfaceScalarField f("tagFlux",transport.flux());
            scalar total=0, upstream=0, rate=0, outgoing=0, reverse=0;
            scalarField flux(heights.size(),0.);
            forAll(volumes,celli)
            {
                const scalar value=tag[celli]*rho[celli]*volumes[celli];
                total+=value;
                if (mesh.C()[celli].x()<cut) upstream+=value;
                rate+=(rho[celli]-rho.oldTime()[celli])*volumes[celli]/runTime.deltaTValue();
            }
            forAll(f.boundaryField(),bi)
            {
                outgoing+=sum(f.boundaryField()[bi]);
                rate+=sum(phi.boundaryField()[bi]);
            }
            forAll(tap,k)
            {
                const label facei=tap[k];
                const scalar amount=f[facei]*sign(mesh.Sf()[facei].x());
                flux[layer[k]]+=amount;
                reverse-=min(scalar(0),amount);
            }
            samples<<runTime.value()<<" "<<runTime.deltaTValue()<<" "<<total<<" "<<upstream
                   <<" "<<-sum(f.boundaryField()[mouthi])<<" "<<sum(f.boundaryField()[inleti])
                   <<" "<<sum(f.boundaryField()[outi])<<" "<<outgoing<<" "<<reverse
                   <<" "<<gMin(tag.primitiveField())<<" "<<gMax(tag.primitiveField())<<" "<<rate
                   <<" "<<gMin(thermo.T().primitiveField())<<" "<<gMax(thermo.T().primitiveField());
            forAll(flux,k) samples<<" "<<flux[k];
            samples<<endl;
        }
    }
}
