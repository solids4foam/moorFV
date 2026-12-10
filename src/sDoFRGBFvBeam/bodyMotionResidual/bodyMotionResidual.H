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

Class
    Foam::fv::bodyMotionResidual

Description
    Hands the sixDoFRigidBodyMotionFvBeam coupling residual to PIMPLE's
    residualControl, so that the outer correctors can stop on it.

    The motion solver computes the residual (the change in the fluid load on
    the body between outer correctors, over the body's weight) when the mesh
    moves, and stores it in its placeholder field bodyMotion. It cannot record
    it with the solver performances itself: with alpha sub-cycling
    (nAlphaSubCycles > 1) the solver performances are cleared once per outer
    corrector, after the mesh moves and before the pressure solve, so PIMPLE
    would never see it. This option records it from the U equation, which
    interFoam builds after the alpha sub-cycles in every outer corrector
    (with or without the momentum predictor), so it is there when PIMPLE
    checks its residualControl at the start of the next corrector.

    The residual is recorded once per U equation, i.e. once per outer
    corrector, so the mesh must move in every corrector
    (moveMeshOuterCorrectors yes). It is 1 on the first corrector of each
    time step (nothing to compare with yet), so at least two correctors and
    the final one are run. Use tolerance, with relTol 0: the solver
    performances are cleared every corrector, so PIMPLE's relTol would
    compare with the current corrector only. Does not change the U
    equation.

Usage
    In system/fvOptions (or constant/fvOptions):
    \verbatim
    couplingResidual
    {
        type            bodyMotionResidual;
        fields          (U);        // optional, default (U)
    }
    \endverbatim
    and in system/fvSolution:
    \verbatim
    PIMPLE
    {
        nOuterCorrectors 50;        // the most allowed
        residualControl
        {
            bodyMotion { tolerance 1e-4; relTol 0; }
        }
    }
    \endverbatim

SourceFiles
    bodyMotionResidual.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_fv_bodyMotionResidual_H
#define Foam_fv_bodyMotionResidual_H

#include "fvOption.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                     Class bodyMotionResidual Declaration
\*---------------------------------------------------------------------------*/

class bodyMotionResidual
:
    public fv::option
{
    // Private Data

        //- Name of the motion solver's residual field
        word residualFieldName_;


public:

    //- Runtime type information
    TypeName("bodyMotionResidual");


    // Constructors

        //- Construct from components
        bodyMotionResidual
        (
            const word& name,
            const word& modelType,
            const dictionary& dict,
            const fvMesh& mesh
        );

        //- No copy construct
        bodyMotionResidual(const bodyMotionResidual&) = delete;

        //- No copy assignment
        void operator=(const bodyMotionResidual&) = delete;


    //- Destructor
    virtual ~bodyMotionResidual() = default;


    // Member Functions

        //- Record the residual (the equation is not changed)
        virtual void constrain(fvMatrix<vector>& eqn, const label fieldi);

        //- Read dictionary
        virtual bool read(const dictionary& dict);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
