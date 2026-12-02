/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "beamFoamCoupled.H"
#include "finiteVolumeBeam.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace sixDoFFvBeamSolvers
{
    defineTypeNameAndDebug(beamFoamCoupled, 0);
    addToRunTimeSelectionTable(sixDoFFvBeamSolver, beamFoamCoupled, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sixDoFFvBeamSolvers::beamFoamCoupled::beamFoamCoupled
(
    const dictionary& dict,
    sixDoFRigidBodyMotionFvBeam& body
)
:
    sixDoFFvBeamSolver(dict, body),
    fluidRelaxation_(dict.getOrDefault<scalar>("fluidRelaxation", 1)),
    relaxationStarted_(false),
    fluidForcePrev_(Zero),
    fluidMomentPrev_(Zero)
{
    if (fluidRelaxation_ <= 0 || fluidRelaxation_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "fluidRelaxation must be in (0, 1]; got " << fluidRelaxation_
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::sixDoFFvBeamSolvers::beamFoamCoupled::solve
(
    bool firstIter,
    const vector& fGlobal,
    const vector& tauGlobal,
    scalar deltaT,
    scalar deltaT0
)
{
    typedef sixDoFRigidBodyMotionFvBeamRestraints::finiteVolumeBeam
        finiteVolumeBeam;

    // Applied load: fluid force and moment with the weight, plus any other
    // restraints at the current state (explicit). Moments about the centre
    // of rotation, which is the centre of mass
    const point CoR = centreOfRotation();

    // Body acceleration of the previous call, at which the fluid load was
    // computed; its change measures the coupling convergence
    const vector aPrevIter = a();

    vector force = fGlobal;
    vector moment = tauGlobal;

    // Fluid load relaxation. The moment is relaxed in body axes, as
    // FvBeamNewmark relaxes the torque; Q is the orientation the moment was
    // computed at
    if (fluidRelaxation_ < 1)
    {
        vector momentBody = (Q().T() & tauGlobal);

        if (relaxationStarted_)
        {
            force =
                fluidForcePrev_ + fluidRelaxation_*(force - fluidForcePrev_);
            momentBody =
                fluidMomentPrev_
              + fluidRelaxation_*(momentBody - fluidMomentPrev_);
        }

        relaxationStarted_ = true;
        fluidForcePrev_ = force;
        fluidMomentPrev_ = momentBody;

        moment = (Q() & momentBody);
    }

    const vector fluidForce = force;

    const finiteVolumeBeam* beamRestraint = nullptr;

    forAll(restraints(), rI)
    {
        const sixDoFRigidBodyMotionFvBeamRestraint& restraint =
            restraints()[rI];

        if (isA<finiteVolumeBeam>(restraint))
        {
            if (beamRestraint)
            {
                FatalErrorInFunction
                    << "beamFoamCoupled supports one finiteVolumeBeam "
                    << "restraint" << abort(FatalError);
            }

            beamRestraint = &refCast<const finiteVolumeBeam>(restraint);
            continue;
        }

        point rP = Zero;
        vector rF = Zero;
        vector rM = Zero;

        restraint.restrain(body_, rP, rF, rM);

        force += rF;
        moment += rM + ((rP - CoR) ^ rF);
    }

    if (!beamRestraint)
    {
        FatalErrorInFunction
            << "beamFoamCoupled needs a finiteVolumeBeam restraint"
            << abort(FatalError);
    }

    // Constraint projections: translation in global axes; rotation is held
    // in body axes (it acts on pi), so turn it into global axes
    const tensor tC = tConstraints();
    const tensor rC = (Q() & rConstraints() & Q().T());

    const RigidBodyEndState state =
        beamRestraint->solveMonolithic(body_, force, moment, tC, rC, dict_);

    // Accept beamFoam's state as it is. The motion stores the angular
    // momentum and torque in body axes
    const tensor J
    (
        body_.momentOfInertia().xx(), 0, 0,
        0, body_.momentOfInertia().yy(), 0,
        0, 0, body_.momentOfInertia().zz()
    );

    centreOfRotation() = initialCentreOfRotation() + state.displacement;
    Q() = state.orientation;
    v() = state.velocity;
    a() = state.acceleration;
    pi() = (J & (state.orientation.T() & state.angularVelocity));
    tau() = (state.orientation.T() & (moment + state.beamTorque));

    Info<< "beamFoamCoupled: centre of rotation " << centreOfRotation()
        << ", velocity " << v()
        << ", angular velocity " << state.angularVelocity
        << ", beam force " << state.beamForce
        << ", Newton iterations " << state.iterations << endl;

    // Coupling convergence: change in body acceleration since the previous
    // call (the previous outer corrector, or the previous time step on the
    // first corrector)
    Info<< "beamFoamCoupled: fluid force " << fGlobal;

    if (fluidRelaxation_ < 1)
    {
        Info<< ", relaxed " << fluidForce;
    }

    Info<< ", first corrector " << firstIter
        << ", acceleration change "
        << mag(a() - aPrevIter)/max(mag(a()), VSMALL) << endl;
}


// ************************************************************************* //
