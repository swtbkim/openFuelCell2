/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "couplingModel.H"
#include "regionTypeList.H"
#include "volumeCoupling.H"
#include "surfaceCoupling.H"
#include "batteryCoupling.H"
#include "surfaceReactionModel.H"
#include "lithiumIonBattery.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(couplingModel, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::couplingModel::couplingModel(regionTypeList& regions)
:
    regions_(regions)
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::couplingModel> Foam::couplingModel::New
(
    const fvMesh& mesh,
    const dictionary& cellProperties,
    regionTypeList& regions
)
{
    autoPtr<surfaceReactionModel> surface(surfaceReactionModel::New(mesh));
    autoPtr<couplingModel> model;

    if (cellProperties.found("battery"))
    {
        if (surface)
        {
            FatalIOErrorInFunction(cellProperties)
                << "Select either battery or surfaceElectroChemistry"
                << exit(FatalIOError);
        }
        model.reset
        (
            new batteryCoupling
            (
                regions,
                autoPtr<lithiumIonBattery>
                (
                    new lithiumIonBattery
                    (
                        mesh,
                        cellProperties.subDict("battery")
                    )
                )
            )
        );
    }
    else if (surface)
    {
        model.reset(new surfaceCoupling(regions, std::move(surface)));
    }
    else
    {
        model.reset(new volumeCoupling(regions));
    }

    Info<< "Electrochemical coupling: " << model->type() << nl << endl;

    return model;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::couplingModel::correct()
{
    regions_.correct();
}


// ************************************************************************* //
