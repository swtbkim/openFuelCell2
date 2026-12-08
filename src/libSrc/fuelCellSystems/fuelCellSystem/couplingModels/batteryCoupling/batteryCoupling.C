/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "batteryCoupling.H"
#include "lithiumIonBattery.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(batteryCoupling, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::batteryCoupling::batteryCoupling
(
    regionTypeList& regions,
    autoPtr<lithiumIonBattery>&& battery
)
:
    couplingModel(regions),
    battery_(std::move(battery))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::batteryCoupling::~batteryCoupling()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::batteryCoupling::solve(const label nCouplingIter, const scalar)
{
    battery_->solve(nCouplingIter);
}


// ************************************************************************* //
