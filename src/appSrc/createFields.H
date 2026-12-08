/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Construct the fuel-cell system and expose main-mesh thermal field
    references and the local-time-stepping switch.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

// Construct all sub-mesh models and their main-mesh thermal coupling.

Info<< "Creating fuel cell system\n" << endl;

// Read the gravity field
#include "readGravitationalAcceleration.H"

fuelCellSystem fuelCell(mesh);

// Regional models also provide the local-time-step configuration.
regionTypeList& regions = fuelCell.regions();

// Enable local time stepping if any participating sub-mesh requests it.
bool LTS = false;

forAll(regions, regionI)
{
    LTS = LTS || fv::localEulerDdt::enabled(regions[regionI]);
}
