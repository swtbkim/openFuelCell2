/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceCoupling.H"
#include "regionTypeList.H"
#include "surfaceReactionModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(surfaceCoupling, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::surfaceCoupling::surfaceCoupling
(
    regionTypeList& regions,
    autoPtr<surfaceReactionModel>&& model
)
:
    couplingModel(regions),
    model_(std::move(model))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::surfaceCoupling::~surfaceCoupling()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::surfaceCoupling::correct()
{
    regions_.correct();
    model_->correct();
}


void Foam::surfaceCoupling::solve(const label, const scalar)
{
    correct();
    regions_.solve();
    model_->finalize();
}


void Foam::surfaceCoupling::addHeat(fuelCellSystem& fuelCell) const
{
    model_->addHeat(fuelCell);
}


// ************************************************************************* //
