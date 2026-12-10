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

#include "bodyMotionResidual.H"
#include "fvMatrices.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(bodyMotionResidual, 0);
    addToRunTimeSelectionTable(option, bodyMotionResidual, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::bodyMotionResidual::bodyMotionResidual
(
    const word& name,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::option(name, modelType, dict, mesh),
    residualFieldName_("bodyMotion")
{
    read(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::fv::bodyMotionResidual::constrain
(
    fvMatrix<vector>& eqn,
    const label fieldi
)
{
    const volScalarField* fieldPtr =
        mesh_.findObject<volScalarField>(residualFieldName_);

    if (!fieldPtr)
    {
        FatalErrorInFunction
            << "No field " << residualFieldName_ << ": the mesh motion "
            << "solver must be sixDoFRigidBodyMotionFvBeam"
            << exit(FatalError);
    }

    // Uniform; gMax for processors without cells
    const scalar residual = gMax(fieldPtr->primitiveField());

    if (residual >= 0)
    {
        mesh_.data().setSolverPerformance
        (
            residualFieldName_,
            SolverPerformance<scalar>
            (
                typeName,
                residualFieldName_,
                residual,
                residual,
                1
            )
        );
    }
}


bool Foam::fv::bodyMotionResidual::read(const dictionary& dict)
{
    if (fv::option::read(dict))
    {
        fieldNames_ =
            coeffs_.getOrDefault<wordList>("fields", wordList(1, "U"));
        applied_.setSize(fieldNames_.size(), false);

        return true;
    }

    return false;
}


// ************************************************************************* //
