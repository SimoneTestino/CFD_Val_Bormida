// SPDX-License-Identifier: GPL-3.0-or-later
// A one-hour nested flow test with explicit, paired thermal interventions.
// All binary input is local. No station observation is an argument to this solver.
#include <iostream>
#include <cmath>
#include <iomanip>
#include "fvCFD.H"
#include "constrainHbyA.H"
#include "Neumann.H"
#include "mixedFvPatchFields.H"

using namespace Foam;

template<class T>
void readArray(UList<T>& dst)
{
    const std::streamsize bytes = std::streamsize(dst.size())*sizeof(T);
    std::cin.read(reinterpret_cast<char*>(dst.data()),bytes);
    if (!std::cin || std::cin.gcount()!=bytes)
    {
        FatalErrorInFunction << "Incomplete binary input" << exit(FatalError);
    }
}

template<class T>
void writeArray(const UList<T>& src)
{
    std::cout.write(reinterpret_cast<const char*>(src.cdata()),src.size()*sizeof(T));
}

struct Weather
{
    vectorField wind;
    scalarField theta, reference, diffusivity, heat;
    explicit Weather(label n) : wind(n), theta(n), reference(n), diffusivity(n), heat(n)
    {
        readArray(wind);
        readArray(theta);
        readArray(reference);
        readArray(diffusivity);
        readArray(heat);
    }
};

scalar impose
(
    const fvMesh& mesh, volVectorField& U, volScalarField& q,
    const vectorField& target, const scalarField& ambient,
    List<scalarField>& boundaryFlow, const surfaceScalarField* carrier=nullptr
)
{
    // One normal correction minimises the area-weighted squared perturbation.
    scalar area=0,net=0;
    forAll(mesh.boundary(),p)
    {
        const word& patch=mesh.boundary()[p].name();
        if (patch=="ground" || patch=="top") continue;
        const auto& sf=mesh.Sf().boundaryField()[p];
        const auto& cells=mesh.boundary()[p].faceCells();
        forAll(cells,i)
        {
            net += sf[i] & target[cells[i]];
            area += mag(sf[i]);
        }
    }
    const scalar dn=net/area;
    forAll(mesh.boundary(),p)
    {
        const word& patch=mesh.boundary()[p].name();
        if (patch=="ground" || patch=="top") continue;
        const auto& sf=mesh.Sf().boundaryField()[p];
        const auto& cells=mesh.boundary()[p].faceCells();
        auto& ub=refCast<mixedFvPatchVectorField>(U.boundaryFieldRef()[p]);
        auto& qb=refCast<mixedFvPatchScalarField>(q.boundaryFieldRef()[p]);
        auto& flux=boundaryFlow[p];
        flux.setSize(cells.size());
        forAll(cells,i)
        {
            ub.refValue()[i]=target[cells[i]]-dn*sf[i]/mag(sf[i]);
            qb.refValue()[i]=ambient[cells[i]];
            flux[i]=sf[i] & ub.refValue()[i];
            // Advection uses the previous projected flux. A prescribed scalar
            // on a leaving face can extract more heat than is present locally.
            const scalar incoming=(carrier ? carrier->boundaryField()[p][i] : flux[i])<0;
            ub.valueFraction()[i]=incoming;
            qb.valueFraction()[i]=incoming;
        }
    }
    U.correctBoundaryConditions();
    q.correctBoundaryConditions();
    return dn;
}

void prescribe(surfaceScalarField& f, const List<scalarField>& boundaryFlow)
{
    // Slip on ground and top. All outer fluxes are prescribed after balancing.
    const auto& mesh=f.mesh();
    forAll(mesh.boundary(),p)
    {
        const word& patch=mesh.boundary()[p].name();
        if (patch=="ground" || patch=="top") f.boundaryFieldRef()[p]=scalar(0);
        else f.boundaryFieldRef()[p] = boundaryFlow[p];
    }
}

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    static_assert(sizeof(scalar)==8 && sizeof(vector)==24,"DP solver required");
    const dictionary& ctl=runTime.controlDict();
    const label n=mesh.nCells();
    const bool modes=ctl.getOrDefault<Switch>("layerSolver",true);
    valley::Neumann layers(mesh);
    int totalPCG=0;
    const label probes=ctl.get<label>("probes");
    const label nCorr=ctl.get<label>("pressureCorrectors");
    const label nPass=ctl.get<label>("pressurePasses");
    const bool restart=ctl.get<Switch>("continueField");
    const scalar fb=ctl.get<scalar>("buoyancySwitch");
    const scalar hs=ctl.get<scalar>("surfaceSwitch");
    const scalar dt=runTime.deltaTValue();
    const scalar duration=runTime.endTime().value();
    if (probes<1 || probes>128 || nCorr<1 || nPass<1 || dt<=0 || duration<=0) return 3;
    scalarField indices(probes),rate(n),drag(n);
    readArray(indices);
    readArray(rate);
    readArray(drag);
    forAll(indices,i) if (!(indices[i]>=0 && indices[i]<n && indices[i]==std::floor(indices[i]))) return 4;
    Weather left(n),right(n);

    volVectorField U(IOobject("U",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField p(IOobject("p",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField q(IOobject("q",runTime.timeName(),mesh,IOobject::MUST_READ,IOobject::NO_WRITE),mesh);
    volScalarField K(IOobject("K",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                     dimensionedScalar(dimViscosity,0.1),"zeroGradient");
    volScalarField lambda(IOobject("lambda",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                          dimensionedScalar(dimless/dimTime,0));
    volScalarField damping(IOobject("damping",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                           dimensionedScalar(dimless/dimTime,0));
    volScalarField heat(IOobject("heat",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                        dimensionedScalar(dimTemperature/dimTime,0));
    volVectorField acceleration(IOobject("drive",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                                dimensionedVector(dimVelocity/dimTime,vector::zero));
    volScalarField buoyancy(IOobject("B",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                            dimensionedScalar(dimVelocity/dimTime,0),"zeroGradient");
    volScalarField height(IOobject("height",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),mesh,
                          dimensionedScalar(dimLength,0),"zeroGradient");
    height.primitiveFieldRef()=mesh.C().primitiveField().component(vector::Z);
    height.correctBoundaryConditions();
    const surfaceScalarField dz(fvc::snGrad(height)*mesh.magSf());
    // The local reconstruction tensor depends only on the stationary mesh.
    // Match fvc::reconstruct without reinverting it on every pressure pass.
    const surfaceVectorField unit(mesh.Sf()/mesh.magSf());
    const volTensorField projector(inv(fvc::surfaceSum(unit*mesh.Sf())));
    auto vectorCorrection=[&](const surfaceScalarField& flux)
    {
        return projector & fvc::surfaceSum(unit*flux);
    };
    lambda.primitiveFieldRef()=rate;
    const auto& volume=mesh.V();
    if (restart)
    {
        readArray(U.primitiveFieldRef());
        readArray(q.primitiveFieldRef());
        readArray(p.primitiveFieldRef());
    }
    else
    {
        U.primitiveFieldRef()=left.wind;
        q.primitiveFieldRef()=left.theta;
    }
    List<scalarField> boundaryFlow(mesh.boundary().size());
    impose(mesh,U,q,left.wind,left.theta,boundaryFlow);
    p.correctBoundaryConditions();
    surfaceScalarField phi(IOobject("phi",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),fvc::flux(U));
    if (restart)
    {
        readArray(phi.primitiveFieldRef());
        forAll(mesh.boundary(),b)readArray(phi.boundaryFieldRef()[b]);
    }
    else
    {
        prescribe(phi,boundaryFlow);
        const surfaceScalarField before(phi);
        const volScalarField divergence(fvc::div(phi));
        for(label i=0;i<8;i++)
        {
            fvScalarMatrix solveP(fvm::laplacian(runTime.deltaT(),p)==divergence);
            if(modes) totalPCG+=layers.solve(solveP,p,1e-9,i==0);
            else {solveP.setReference(n-1,0);solveP.solve();}
            if(i==7)phi-=solveP.flux();
        }
        U+=fvc::reconstruct(phi-before);
        U.correctBoundaryConditions();
    }
    if (std::cin.peek()!=std::char_traits<char>::eof()) return 5;
    U.oldTime();
    q.oldTime();
    phi.oldTime();
    const scalar initDiv=gMax(mag(fvc::div(phi))().primitiveField());
    Info().precision(15);
    Info<<"initialDiv "<<initDiv<<nl;
    label steps=0;
    const label nSteps=label(std::round(duration/dt));
    scalarField observations((nSteps+1)*probes*4,0);
    vectorField aim(n);
    scalarField temp(n);
    auto sample=[&](label step)
    {
        forAll(indices,j)
        {
            const label i=label(indices[j]),offset=(step*probes+j)*4;
            const auto& wind=U.primitiveField()[i];
            observations[offset]=wind.x();
            observations[offset+1]=wind.y();
            observations[offset+2]=wind.z();
            observations[offset+3]=q.primitiveField()[i];
        }
    };
    sample(0);
    while (runTime.loop())
    {
        if(++steps>nSteps) return 6;
        const scalar t=runTime.value()/duration;
        const scalar m=t-dt/(2*duration);
        const scalarField oldQ(q.primitiveField());
        auto& inc=heat.primitiveFieldRef();
        auto& km=K.primitiveFieldRef();
        auto& dragRate=damping.primitiveFieldRef();
        scalar fluxHeat=0, minK=GREAT;
        for(label i=0;i<n;++i)
        {
            aim[i]=(1-t)*left.wind[i]+t*right.wind[i];
            temp[i]=(1-t)*left.theta[i]+t*right.theta[i];
            km[i]=(1-m)*left.diffusivity[i]+m*right.diffusivity[i];
            minK=min(minK,km[i]);
            const scalar forcing=hs*((1-m)*left.heat[i]+m*right.heat[i]);
            fluxHeat+=forcing*volume[i];
            inc[i]=forcing+rate[i]*temp[i];
            const vector& lastU=U.primitiveField()[i];
            dragRate[i]=rate[i]+drag[i]*Foam::sqrt(sqr(lastU.x())+sqr(lastU.y()));
        }
        if(minK<0) return 7;
        K.correctBoundaryConditions();
        const scalar adjust=impose(mesh,U,q,aim,temp,boundaryFlow,&phi);
        // Use the preceding, already projected face field for both advective terms.
        const scalar co=0.5*dt*gMax(fvc::surfaceSum(mag(phi))().primitiveField()/volume);
        fvScalarMatrix energy
        (
            fvm::ddt(q)+fvm::div(phi,q)-fvm::laplacian(K,q)+fvm::Sp(lambda,q)==heat
        );
        energy.solve();
        const surfaceScalarField heatFlux(energy.flux());
        scalar exterior=0;
        forAll(mesh.boundary(),j)exterior+=gSum(heatFlux.boundaryField()[j]);
        scalar tendency=0,exchange=0;
        auto& body=acceleration.primitiveFieldRef();
        auto& b=buoyancy.primitiveFieldRef();
        for(label i=0;i<n;++i)
        {
            const scalar theta=q.primitiveField()[i];
            const scalar db=theta-((1-t)*left.reference[i]+t*right.reference[i]);
            tendency+=volume[i]*(theta-oldQ[i])/dt;
            exchange+=volume[i]*rate[i]*(temp[i]-theta);
            body[i]=rate[i]*aim[i];
            b[i]=fb*9.80665*db/285;
        }
        buoyancy.correctBoundaryConditions();
        // Use the identical corrected normal stencil for hydrostatic support
        // and for pressure. Both vanish on the prescribed-flux boundary.
        const surfaceScalarField support(fvc::interpolate(buoyancy)*dz);
        fvVectorMatrix momentum
        (
            fvm::ddt(U)+fvm::div(phi,U)-fvm::laplacian(K,U)+fvm::Sp(damping,U)==acceleration
        );
        solve(momentum==vectorCorrection(support-fvc::snGrad(p)*mesh.magSf()));
        const volScalarField inverse(1.0/momentum.A());
        const surfaceScalarField invFace(fvc::interpolate(inverse));
        const surfaceScalarField lift(invFace*support);
        const surfaceScalarField corr(invFace*fvc::ddtCorr(U,phi));
        for(label k=0;k<nCorr;++k)
        {
            volVectorField pred(constrainHbyA(inverse*momentum.H(),U,p));
            surfaceScalarField trial
            (
                "trial",fvc::flux(pred)+corr+lift
            );
            prescribe(trial,boundaryFlow);
            const volScalarField net(fvc::div(trial));
            // A cold start has no preceding thermal pressure. Resolve its
            // non-orthogonal terms before accepting the first correction.
            const label passes=(!restart && steps==1 && k==0) ? max(nPass,10) : nPass;
            for(label j=0;j<passes;++j)
            {
                fvScalarMatrix solveP(fvm::laplacian(invFace,p)==net);
                if(modes) totalPCG+=layers.solve(solveP,p,j+1==passes ? 1e-9:1e-8,j==0 && k==0);
                else {solveP.setReference(n-1,0);solveP.solve();}
                if(j+1==passes)
                {
                    const surfaceScalarField push(solveP.flux());
                    phi=trial-push;
                    U=pred+inverse*vectorCorrection((lift-push)/invFace);
                }
            }
            U.correctBoundaryConditions();
        }
        const volScalarField absDiv(mag(fvc::div(phi)));
        const scalar vmax=gMax(mag(U)().primitiveField());
        const scalar qlo=gMin(q.primitiveField()),qhi=gMax(q.primitiveField());
        const scalar local=gMax(absDiv.primitiveField());
        const scalar mean=absDiv.weightedAverage(volume).value();
        Info<<"nestedBudget "<<steps<<" "<<co<<" "<<adjust<<" "<<vmax<<" "<<qlo<<" "<<qhi
            <<" "<<local<<" "<<mean<<" "<<tendency<<" "<<exterior<<" "<<exchange<<" "<<fluxHeat<<nl;
        if(!std::isfinite(local+mean+vmax+qlo+qhi+tendency+exchange+exterior+fluxHeat)
            || vmax>100 || qlo < -80 || qhi>100 || local>0.05) return 8;
        sample(steps);
    }
    if(steps!=nSteps)return 9;
    Info<<"pressureIterations "<<totalPCG<<nl<<flush;
    std::cout<<"NESTED-FLOW-BEGIN"<<std::endl;
    writeArray(observations);
    writeArray(U.primitiveField());
    writeArray(q.primitiveField());
    writeArray(p.primitiveField());
    writeArray(phi.primitiveField());
    forAll(mesh.boundary(),j)writeArray(phi.boundaryField()[j]);
    std::cout.flush();
    return std::cout?0:10;
}
