// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved.
// SPDX-License-Identifier: Apache-2.0
// Changed by WASMLib (https://github.com/au12/WASMLib): each change is marked "WASMLib:" below and listed in
// smlib/README.md.

/**********************************************************************
FILE NAME: SmApiBrep.cpp

PURPOSE:
    Contains popular high level "C" type functions that operate on SmBreps.
    Additional functions exist in SMLib

**********************************************************************/

#include "StdAfx.h"

#include "SmApiBrep.h"
#include "SmApiGeneral.h"

#include <SmBrepCutting.h>
#include <SmCopyBrepMap.h>
#include "SmTess.h"
#include "SmHCR.h"
#include <SmMapPtrToPtr.h>
#include <SmTopologySweep.h>
#include <SmTransSweepGeometry.h>
#include <SmRotationalSweepGeometry.h>
#include <SmFilletExecutive.h>
#include <SmFilletStandardSolver.h>
#include <SmOffsetExecutive.h>
#include <SmStitch.h>
#include <SmTol.h>
#include <SmLoop.h>
#include <SmTopologySolver.h>

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

#if SM_DEBUG_CODE
static const SmVector3d s_kBlack(0, 0, 0);
static const SmVector3d s_kBlue (0, 0, 1);
static const SmVector3d s_kGreen(0, 1, 0);
static const SmVector3d s_kRed  (1, 0, 0);
#endif

/*******************************************************************//**
PURPOSE --- Add zero-initialized slots for caller-owned curve outputs.

NOTES --- SmTArray::SetSize clears existing pointers if allocation fails.
          Allocate a replacement first, then transfer its buffer without
          another allocation. On failure the caller's array is unchanged.
***********************************************************************/
static SmApiStatus SmApiAddCurveOutputSlots
(
    SmTArray<SmCurve*>& rCurves,          ///< [in/out]: Existing outputs followed by new NULL slots
    ULONG               lAdditional      ///< [in ]: Number of slots to add
)
{
    const ULONG lOldSize = rCurves.GetSize();
    if( lAdditional == 0 )
        return SM_SUCCESS;
    if( lAdditional >= SM_BIG_ULONG - lOldSize )
        return SM_ERR_OUT_OF_MEMORY;
    const ULONG lNewSize = lOldSize + lAdditional;
    if( lNewSize <= rCurves.GetDataSize() )
    {
        rCurves.SetSize(lNewSize); // Already allocated; cannot fail to grow.
        return SM_SUCCESS;
    }

    SmTArray<SmCurve*> sGrown;
    if( sGrown.SetSize(lNewSize) >= SM_BIG_ULONG )
        return SM_ERR_OUT_OF_MEMORY;
    for( ULONG ii = 0; ii < lOldSize; ++ii )
        sGrown[ii] = rCurves[ii];

    // SetArray releases only owned storage, never the curves or borrowed
    // storage. The destination takes ownership of the replacement buffer.
    rCurves.SetArray(sGrown.GetDataSize(), sGrown.GetDataArray(), lNewSize);
    rCurves.SetIsBorrowed(FALSE);
    sGrown.SetIsBorrowed(TRUE);
    return SM_SUCCESS;
}

/*******************************************************************//**
PURPOSE --- Deep-copy caller-supplied profile curves into context-owned
            copies for the sweep / revolution wrappers below.

NOTES --- The sweep / revolution kernel paths
          (SmPrimitiveCreation::CreateLinearSweep, CreateRotationalSweep,
          and CreateTaperExtrude) consume - and sometimes delete - the
          SmCurve objects handed to them, stripping the internal NURB out
          of analytic inputs.  The public API and the Python bindings
          layered on top of it promise the caller's curves survive the
          call unchanged, so every consuming wrapper sweeps copies rather
          than the originals.  The copies are owned by the modeling
          context and are consumed / freed by the kernel.
***********************************************************************/
static SmApiStatus SmApiCopyCurvesForConsumingSweep
(
    const SmContext&          crContext,     ///< [in ]: Context that owns the copies
    const SmTArray<SmCurve*>& rInputCurves,  ///< [in ]: Caller-owned curves (left unchanged)
    SmTArray<SmCurve*>&       rCurveCopies   ///< [out]: Context-owned copies for the kernel to consume
)
{
    rCurveCopies.RemoveAll();
    for( ULONG ii = 0; ii < rInputCurves.GetSize(); ii++ )
    {
        SmCurve* pInput = rInputCurves[ii];
        SmCurve* pCopy = NULL;
        SmStatus stat = SM_ERR_INVALID_INPUT;
        if( pInput != NULL )
        {
            stat = pInput->Copy( crContext, pCopy );
            if( stat == SM_SUCCESS && pCopy == NULL )
                stat = SM_ERR;
        }
        if( stat != SM_SUCCESS )
        {
            for( ULONG jj = 0; jj < rCurveCopies.GetSize(); jj++ )
                delete rCurveCopies[jj];
            rCurveCopies.RemoveAll();
            return stat;
        }

        rCurveCopies.Add( pCopy );
    }
    return SM_SUCCESS;
}

/*******************************************************************//**
PURPOSE --- Validate a public N-ary Boolean input list without consuming it.
***********************************************************************/
static SmBoolean SmApiMergeBrepsInputsAreValid
(
    const SmTArray<SmBrep*>& rBreps
)
{
    if( rBreps.GetSize() < 2 )
        return FALSE;

    for( ULONG ii = 0; ii < rBreps.GetSize(); ii++ )
    {
        if( rBreps[ii] == NULL )
            return FALSE;

        for( ULONG jj = 0; jj < ii; jj++ )
            if( rBreps[ii] == rBreps[jj] )
                return FALSE;
    }

    return TRUE;
}

/*******************************************************************//**
PURPOSE --- Map the public Boolean enum to SmMerge::merge_breps' legacy
            zero-based operation selector.
***********************************************************************/
static SmBoolean SmApiMergeBrepsKernelOperation
(
    SmBooleanOperationType eOperation,
    ULONG&                  rlKernelOperation
)
{
    switch( eOperation )
    {
        case SM_BO_UNION:
            rlKernelOperation = 0;
            return TRUE;
        case SM_BO_INTERSECTION:
            rlKernelOperation = 1;
            return TRUE;
        case SM_BO_DIFFERENCE:
            rlKernelOperation = 2;
            return TRUE;
        case SM_BO_MERGE:
            rlKernelOperation = 3;
            return TRUE;
        default:
            return FALSE;
    }
}

/*******************************************************************//**
PURPOSE --- Validate the operands of a two-Brep Boolean before the kernel
            modifies or deletes either of them.

NOTES ---   The kernel modifies pBrep1 in place and deletes pBrep2, so the
            same Brep cannot be both operands. SM_BO_EXTRACT_SEPARATE has no
            single result: the kernel deletes both inputs and leaves the
            pieces in SmMerge members that nothing frees.
***********************************************************************/
static SmApiStatus SmApiValidateBooleanOperands
(
    SmBrep*                pBrep1,     ///< [in ]: Primary operand
    SmBrep*                pBrep2,     ///< [in ]: Second operand
    SmBooleanOperationType eOperation, ///< [in ]: Requested operation
    SmBrep*&               rpResult    ///< [out]: Cleared
)
{
    rpResult = NULL;
    if( pBrep1 == NULL || pBrep2 == NULL || pBrep1 == pBrep2 )
        return SM_ERR_INVALID_INPUT;
    if( eOperation == SM_BO_EXTRACT_SEPARATE )
        return SM_ERR_INVALID_INPUT;
    return SM_SUCCESS;
}

/*******************************************************************//**
PURPOSE --- WASMLib: one side of a skin, for wl_SettleRegions
***********************************************************************/
struct wl_Side { SmShell* s; std::vector<size_t> mates; double volume = 0; std::vector<std::pair<double, SmPoint3d>> on; std::vector<SmPoint3d> tri; SmRegion* into = NULL; };

/*******************************************************************//**
PURPOSE --- WASMLib: do the labels hold as they are? (wl_SettleRegions)

USAGE NOTES --- Straight lines are run right through the part, askew to what parts are built along, at least one through
every skin. From one hit to the next along a line is one space, and before the first and after the last is the outside. So the
sides of skins that look into one space are linked; when each lot of linked sides has a label of its own, the labels are what
they should be, whatever the skins' shapes. Only clean hits count (a face, and not at a glance): a line that has another kind
is given up for one somewhere else. FALSE where that settles nothing, or says they're wrong. It takes a few milliseconds;
the mesh that wl_SettleRegions falls back on took as long as the boolean, on every cut in a part with a loose pin in it.
***********************************************************************/
static bool wl_LabelsHold( SmBrep* pBrep, std::vector<wl_Side>& side, const std::unordered_map<const SmShell*, size_t>& at, SmRegion* pOut, const SmExtent3d& sAll )
{
    const size_t n = side.size();
    std::vector<size_t> up( n + 1 );   // (the last: the outside)
    for( size_t i = 0; i <= n; i++ ) up[i] = i;
    const auto root = [&]( size_t i ) { while( up[i] != i ) i = up[i] = up[up[i]]; return i; };
    const auto space = [&]( size_t i ) { return i == n ? pOut : side[i].s->GetRegion(); };

    // each skin's faces, the widest first (a skin: the faces between two sides. A side can have more than one across from it:
    // the outside of two solids that touch along a line is all one)
    std::vector<std::pair<size_t, size_t>> skins;
    std::unordered_map<size_t, size_t> which;
    const auto skinOf = [&]( size_t a, size_t b ) { const auto w = which.emplace( std::min( a, b ) * n + std::max( a, b ), skins.size() ); if( w.second ) skins.push_back( { std::min( a, b ), std::max( a, b ) } ); return w.first->second; };
    std::vector<std::vector<std::pair<double, SmFace*>>> faces;
    SmTArray<SmFace*> sFaces;
    pBrep->GetFaces( sFaces );
    for( ULONG k = 0; k < sFaces.GetSize(); k++ )
    {
        const SmFaceuse* pUp = sFaces[k]->GetUpwardFaceuse();
        if( pUp == NULL || pUp->GetMate() == NULL ) return false;
        const auto a = at.find( pUp->GetShell() ), b = at.find( pUp->GetMate()->GetShell() );
        if( a == at.end() || b == at.end() || a->second == b->second ) return false;
        SmTArray<SmVertex*> sV;
        sFaces[k]->GetVertices( sV );
        double dWide = 0;
        for( ULONG v = 1; v < sV.GetSize(); v++ ) dWide = std::max( dWide, ( sV[v]->GetPoint() - sV[0]->GetPoint() ).Length() );
        const size_t skin = skinOf( a->second, b->second );
        if( skin >= faces.size() ) faces.resize( skin + 1 );
        faces[skin].push_back( { dWide, sFaces[k] } );
    }
    for( auto& f : faces ) std::stable_sort( f.begin(), f.end(), []( const std::pair<double, SmFace*>& x, const std::pair<double, SmFace*>& y ) { return x.first > y.first; } );

    static const double adWay[7][3] = { { 0.2143, -0.8317, 0.5123 }, { -0.6113, 0.7207, 0.3271 }, { 0.5377, 0.2831, 0.7945 }, { 0.7411, -0.3307, -0.5843 }, { -0.3779, -0.5511, -0.7439 }, { 0.8923, 0.3947, 0.2191 }, { -0.1597, 0.4673, -0.8695 } };
    const double dAcross = ( sAll.GetMax() - sAll.GetMin() ).Length(), dOn = 1e-7 * ( 1.0 + dAcross );
    std::vector<char> bCrossed( skins.size(), 0 );
    const SmTemporaryChangeValue<SmBoolean> sChange( pBrep->m_bEditingEnabled, FALSE );

    // a line through a point on the skin's face: what it links, if every hit along it is clean and the skin is among them
    const auto line = [&]( size_t skin, int iTry ) -> int   // 1: linked, 0: no good, -1: the labels are wrong
    {
        SmFace* pFace = faces[skin][size_t( iTry ) % faces[skin].size()].second;
        SmTArray<SmLoop*> sLoops;
        pFace->GetLoops( sLoops );
        if( sLoops.GetSize() == 0 ) return 0;
        SmTArray<SmEdgeuse*> sEUs;
        sLoops[0]->GetEdgeuses( sEUs );
        if( sEUs.GetSize() == 0 ) return 0;
        SmEdgeuse* pEU = sEUs[ULONG( ( iTry * 3 ) % int( sEUs.GetSize() ) )];
        const SmEdge* pE = pEU->GetEdge();
        if( pE == NULL || pE->GetCurve() == NULL ) return 0;
        const SmExtent1d sIvl = pE->GetInterval();
        SmPoint3d a, b, q;
        SmVector3d sIn, sNormal;
        if( pE->GetCurve()->EvaluatePoint( sIvl.GetMin(), a ) != SM_SUCCESS || pE->GetCurve()->EvaluatePoint( sIvl.Evaluate( 0.5 ), b ) != SM_SUCCESS ) return 0;
        if( pEU->EvaluateBinormal( sIvl.Evaluate( 0.43 + 0.03 * iTry ), FALSE, q, sIn, NULL, &sNormal ) != SM_SUCCESS ) return 0;
        q = q + ( 0.11 * ( b - a ).Length() ) * sIn;
        SmVector3d sWay;
        for( int k = 0; k < 7; k++ ) { const double* w = adWay[( iTry + k ) % 7]; sWay = SmVector3d( w[0], w[1], w[2] ); sWay.Unitize(); if( std::fabs( sWay.Dot( sNormal ) ) > 0.3 ) break; }
        SmPoint3d p = q - ( 1.1 * dAcross ) * sWay;
        std::vector<std::pair<size_t, size_t>> links;
        std::vector<size_t> through;
        size_t before = n;
        bool bEnded = false;
        for( int lHits = 0; lHits < 200 && !bEnded; lHits++ )
        {
            SmSolution sData[8];
            SmSolutionArray sHits( 8, sData );
            if( SmTopologySolver::BrepPointSolve( pBrep, p, SM_SO_RAYFIRE, SM_SR_ALL, SM_EFF_ZERO, SM_BIG_DOUBLE, &sWay, sHits ) != SM_SUCCESS ) return 0;
            const SmSolution* pNext = NULL;
            for( ULONG h = 0; h < sHits.GetSize(); h++ ) if( sHits[h].m_vStart.m_dSolutionValue > 0 && ( pNext == NULL || sHits[h].m_vStart.m_dSolutionValue < pNext->m_vStart.m_dSolutionValue ) ) pNext = &sHits[h];
            if( pNext == NULL ) { links.push_back( { before, n } ); bEnded = true; break; }
            const SmObject* pHit = pNext->m_apObjects[0];
            if( pHit == NULL || !pHit->IsKindOf( SmFace_TYPE ) ) return 0;
            // (an edge or a corner in the same place says it's no clean hit)
            for( ULONG h = 0; h < sHits.GetSize(); h++ ) if( std::fabs( sHits[h].m_vStart.m_dSolutionValue - pNext->m_vStart.m_dSolutionValue ) < 100 * dOn && ( sHits[h].m_apObjects[0] == NULL || !sHits[h].m_apObjects[0]->IsKindOf( SmFace_TYPE ) ) ) return 0;
            const SmFace* pF = static_cast<const SmFace*>( pHit );
            SmVector3d sN;
            if( pF->GetSurface()->EvaluateNormal( SmPoint2d( pNext->m_vStart[0], pNext->m_vStart[1] ), TRUE, TRUE, sN ) != SM_SUCCESS ) return 0;
            const double dInto = sN.Dot( sWay );
            if( std::fabs( dInto ) < 0.05 * sN.Length() ) return 0;
            const SmFaceuse* pUp = pF->GetUpwardFaceuse();
            const size_t above = at.at( pUp->GetShell() ), below = at.at( pUp->GetMate()->GetShell() );
            links.push_back( { before, dInto < 0 ? above : below } );
            before = dInto < 0 ? below : above;
            through.push_back( skinOf( above, below ) );
            p = p + ( pNext->m_vStart.m_dSolutionValue + 10 * dOn ) * sWay;
        }
        if( !bEnded || std::find( through.begin(), through.end(), skin ) == through.end() ) return 0;
        for( const auto& l : links )
        {
            if( space( l.first ) != space( l.second ) ) return -1;
            up[root( l.first )] = root( l.second );
        }
        for( size_t k : through ) bCrossed[k] = 1;
        return 1;
    };
    for( size_t i = 0; i < skins.size(); i++ )
        for( int iTry = 0; iTry < 12 && !bCrossed[i]; iTry++ ) if( line( i, iTry ) < 0 ) return false;
    // (two lots with one label: linked by a line that hasn't been run yet, or one label too few)
    const auto settled = [&]( size_t& odd )
    {
        std::unordered_map<const SmRegion*, size_t> whose;
        whose[pOut] = root( n );
        for( size_t i = 0; i < n; i++ ) { const auto w = whose.emplace( space( i ), root( i ) ); if( !w.second && w.first->second != root( i ) ) { odd = i; return false; } }
        return true;
    };
    for( size_t i = 0; i < skins.size(); i++ ) if( !bCrossed[i] ) return false;
    for( int iMore = 0, odd_ = 0; ; iMore++ )
    {
        size_t odd = size_t( odd_ );
        if( settled( odd ) ) break;
        if( iMore == 24 ) return false;
        size_t skin = 0;
        for( size_t i = 0; i < skins.size(); i++ ) if( skins[i].first == odd || skins[i].second == odd ) skin = i;
        if( line( skin, 1 + iMore ) < 0 ) return false;
    }
    // from the outside in: crossing a skin goes from empty to solid or back, and what a space is first come into by is its
    // outer wall, which goes first in its list
    std::unordered_map<const SmRegion*, int> kind;
    kind[pOut] = 0;
    std::vector<SmRegion*> todo( 1, pOut );
    std::vector<std::pair<SmRegion*, SmShell*>> walls;
    for( size_t k = 0; k < todo.size(); k++ ) for( size_t i = 0; i < 2 * skins.size(); i++ )
    {
        const size_t from = i % 2 ? skins[i / 2].second : skins[i / 2].first, to = i % 2 ? skins[i / 2].first : skins[i / 2].second;
        if( space( from ) != todo[k] ) continue;
        SmRegion* pIn = space( to );
        const int iIs = 1 - kind[todo[k]];
        const auto w = kind.emplace( pIn, iIs );
        if( !w.second ) { if( w.first->second != iIs ) return false; continue; }
        todo.push_back( pIn );
        walls.push_back( { pIn, side[to].s } );
    }
    SmTArray<SmRegion*> sRegions;
    pBrep->GetRegions( sRegions );
    if( kind.size() != sRegions.GetSize() ) return false;
    for( const auto& w : walls ) if( w.first->GetSize() > 1 ) w.first->SetList( w.second );
    for( ULONG i = 0; i < sRegions.GetSize(); i++ ) { const SmBoolean bVoid = kind[sRegions[i]] == 0 ? TRUE : FALSE; if( sRegions[i]->IsVoid() != bVoid ) sRegions[i]->SetIsVoid( bVoid ); }
    return true;
}

/*******************************************************************//**
PURPOSE --- WASMLib: after a boolean, work out afresh which side of every skin is solid and which is empty.

USAGE NOTES --- SmMerge labels regions as it adds and deletes faces, by heuristics and a ray fired from one point of
each skin left over. With a sealed void in the part that could go wrong with every face right: filling a void with a
block that fits it left the whole part marked as a void (a volume of 0), and a cut beside one could hand the void's skin
to the outside, so that the void counted as solid from then on.

In what a boolean of solids makes there is nothing to guess. Every shell (one side of a skin) looks into one space. If it
faces inwards, it's the outer wall of that space, and every space but the outside has exactly one; if it faces outwards,
it belongs to the smallest space whose outer wall goes round it, or to the outside. Crossing a face goes from solid to
empty or back, so starting from the outside, which is empty, the rest follows. That holds for skins inside skins, beside
one another, and touching along a line. One skin (nearly every part) or skins side by side need only a look at the
labels, and for most others a few lines through the part show that they're right (wl_LabelsHold); the rest is worked out
from a coarse mesh, by how far round a point of one shell another goes (its solid angle, which can't graze an edge as a
ray does).

Parts that aren't solids (a wire, a sheet, a face with solid on both sides) are left as they are.
***********************************************************************/
void wl_SettleRegions( SmBrep* pBrep, bool bLook )
{
    if( pBrep == NULL ) return;
    SmTArray<SmShell*> sShells;
    pBrep->GetShells( sShells );
    const size_t n = sShells.GetSize();
    SmRegion* pOut = pBrep->GetInfiniteRegion();
    if( n < 2 || pOut == NULL ) return;
    SmTArray<SmRegion*> sRegions;
    pBrep->GetRegions( sRegions );
    const size_t r = sRegions.GetSize();

    using Side = wl_Side;
    std::vector<Side> side( n );
    std::unordered_map<const SmShell*, size_t> at;
    for( size_t i = 0; i < n; i++ )
    {
        side[i].s = sShells[ULONG( i )];
        if( !side[i].s->IsFaceuseShell() ) return;
        at[side[i].s] = i;
    }
    bool bPairs = true;
    for( size_t i = 0; i < n; i++ )
    {
        SmTArray<SmShell*> sMates;
        if( side[i].s->GetMatedShells( sMates ) != SM_SUCCESS || sMates.GetSize() == 0 ) return;
        for( ULONG j = 0; j < sMates.GetSize(); j++ )
        {
            const auto it = at.find( sMates[j] );
            if( it == at.end() || it->second == i ) return;
            side[i].mates.push_back( it->second );
        }
        bPairs = bPairs && side[i].mates.size() == 1;
    }
    auto label = [&]( SmRegion* pR, bool bVoid ) { if( ( pR->IsVoid() == TRUE ) != bVoid ) pR->SetIsVoid( bVoid ? TRUE : FALSE ); };

    // the usual: one skin, or skins none of which can be inside another, each with the outside on one side of it and a
    // space of its own on the other
    // (unless asked to look: a profile turned exactly half way round now and then comes with the outside on the wrong side)
    if( !bLook && bPairs && r == n / 2 + 1 )
    {
        bool bUsual = true;
        for( size_t i = 0; i < n && bUsual; i++ )
        {
            SmRegion *a = side[i].s->GetRegion(), *b = side[side[i].mates[0]].s->GetRegion();
            bUsual = ( a == pOut ) != ( b == pOut ) && ( a == pOut ? b : a )->GetSize() == 1;
        }
        if( bUsual && n > 2 )
        {
            // (a corner of each outside the other's box says so; the boxes needn't be tight, which took longer to work out
            // than the boolean)
            std::vector<SmExtent3d> sLoose( n );
            std::vector<std::vector<SmPoint3d>> sCorners( n );
            SmTArray<SmFace*> sFaces;
            pBrep->GetFaces( sFaces );
            for( ULONG k = 0; k < sFaces.GetSize(); k++ )
            {
                const SmFaceuse* pUp = sFaces[k]->GetUpwardFaceuse();
                if( pUp == NULL || pUp->GetMate() == NULL ) return;
                SmTArray<SmVertex*> sV;
                sFaces[k]->GetVertices( sV );
                for( const SmShell* pS : { pUp->GetShell(), pUp->GetMate()->GetShell() } )
                {
                    const auto it = at.find( pS );
                    if( it == at.end() ) return;
                    for( ULONG v = 0; v < sV.GetSize(); v++ ) sCorners[it->second].push_back( sV[v]->GetPoint() );
                }
            }
            for( size_t i = 0; i < n; i++ ) if( side[i].s->CalculateBoundingBox( sLoose[i], FALSE ) != SM_SUCCESS ) return;
            for( size_t i = 0; i < n && bUsual; i++ ) for( size_t j = 0; j < n && bUsual; j++ )
            {
                if( i == j || side[i].mates[0] == j ) continue;
                const SmPoint3d l0 = sLoose[j].GetMin(), l1 = sLoose[j].GetMax();
                const double f = 1e-5 + 1e-8 * ( l1 - l0 ).Length();
                bool bOutside = false;
                for( size_t k = 0; k < sCorners[i].size() && !bOutside; k++ )
                {
                    const SmPoint3d& p = sCorners[i][k];
                    bOutside = p.x < l0.x - f || p.y < l0.y - f || p.z < l0.z - f || p.x > l1.x + f || p.y > l1.y + f || p.z > l1.z + f;
                }
                bUsual = bOutside;
            }
        }
        if( bUsual )
        {
            for( ULONG i = 0; i < sRegions.GetSize(); i++ ) label( sRegions[i], sRegions[i] == pOut );
            return;
        }
    }

    // (a box round it all, no tighter than need be: round each face's surface)
    SmExtent3d sAll;
    for( size_t i = 0; i < n; i++ )
    {
        SmExtent3d sOne;
        if( side[i].s->CalculateBoundingBox( sOne, FALSE ) != SM_SUCCESS ) return;
        sAll.AddPoint3d( sOne.GetMin() );
        sAll.AddPoint3d( sOne.GetMax() );
    }
    if( wl_LabelsHold( pBrep, side, at, pOut, sAll ) ) return;

    // a coarse mesh, its triangles sorted by shell and turned to face into the shell's space
    SmTessellationParams sParams;
    sParams.dChordHeightTol = 0.002 * sAll.GetSize().Length();
    sParams.dCurveAngleTolDeg = sParams.dSurfaceAngleTolDeg = 20.0;
    SmPolyBrep* pPoly = NULL;
    SmTArray<SmTessellationFailure> sFails;
    if( SmApiTessellate( pBrep, pPoly, sParams, TRUE, &sFails, NULL ) != SM_SUCCESS || pPoly == NULL ) return;
    SmObjDelete sClean( pPoly );
    SmTArray<SmPolyFace*> sPolys;
    pPoly->GetPolyFaces( sPolys );
    SmTArray<SmPolyEdge*> sLoop;
    for( ULONG i = 0; i < sPolys.GetSize(); i++ )
    {
        const SmTopology* pTopo = sPolys[i]->GetOriginalFace();
        const SmFace* pF = pTopo != NULL && pTopo->IsKindOf( SmFace_TYPE ) ? static_cast<const SmFace*>( pTopo ) : NULL;
        const SmFaceuse* pUp = pF ? pF->GetUpwardFaceuse() : NULL;
        SmPolyLoop* pPL = sPolys[i]->GetOuterPolyLoop();
        if( pUp == NULL || pUp->GetMate() == NULL || pPL == NULL ) continue;
        const auto up = at.find( pUp->GetShell() ), down = at.find( pUp->GetMate()->GetShell() );
        if( up == at.end() || down == at.end() ) return;
        // (the tessellator turns a face's polygons round where its surface's normal points into the material)
        const SmRegion* pR = pUp->GetShell()->GetRegion();
        const bool bTurned = pR != pOut && !pR->IsVoid();
        sLoop.RemoveAll();
        pPL->GetPolyEdges( sLoop );
        for( ULONG j = 1; j + 1 < sLoop.GetSize(); j++ )
        {
            const SmPoint3d a = sLoop[0]->GetStartPolyVertex()->GetPoint(), b = sLoop[bTurned ? j + 1 : j]->GetStartPolyVertex()->GetPoint(), c = sLoop[bTurned ? j : j + 1]->GetStartPolyVertex()->GetPoint();
            const SmVector3d u = b - a, v = c - a;
            const SmVector3d w( u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x );
            const double d = ( a.x * w.x + a.y * w.y + a.z * w.z ) / 6.0;
            const std::pair<double, SmPoint3d> mid( w.Length(), SmPoint3d( ( a.x + b.x + c.x ) / 3, ( a.y + b.y + c.y ) / 3, ( a.z + b.z + c.z ) / 3 ) );
            // (the surface's normal looks into the space above the face)
            Side &A = side[up->second], &B = side[down->second];
            A.volume += d; A.tri.push_back( a ); A.tri.push_back( b ); A.tri.push_back( c ); A.on.push_back( mid );
            B.volume -= d; B.tri.push_back( a ); B.tri.push_back( c ); B.tri.push_back( b ); B.on.push_back( mid );
        }
    }
    size_t lWalls = 0;
    for( Side& k : side )
    {
        if( k.on.empty() || k.volume == 0 ) return;
        const size_t m = k.on.size() < 9 ? k.on.size() : 9;
        std::partial_sort( k.on.begin(), k.on.begin() + m, k.on.end(), []( const std::pair<double, SmPoint3d>& x, const std::pair<double, SmPoint3d>& y ) { return x.first > y.first; } );
        k.on.resize( m );
        if( k.volume < 0 ) lWalls++;
    }
    if( r != lWalls + 1 ) return;

    // a space for each outer wall: the one it has, if no other wall has it already, else one going spare
    std::unordered_map<const SmRegion*, int> taken;
    taken[pOut] = 1;
    for( Side& k : side ) if( k.volume < 0 ) { SmRegion* p = k.s->GetRegion(); if( !taken[p]++ ) k.into = p; }
    std::vector<SmRegion*> spare;
    for( ULONG i = 0; i < sRegions.GetSize(); i++ ) if( !taken[sRegions[i]] ) spare.push_back( sRegions[i] );
    for( Side& k : side ) if( k.volume < 0 && k.into == NULL ) { if( spare.empty() ) return; k.into = spare.back(); spare.pop_back(); }
    // everything else: the smallest space round it
    for( size_t i = 0; i < n; i++ )
    {
        Side& k = side[i];
        if( k.volume < 0 ) continue;
        double dBest = 0;
        k.into = pOut;
        for( size_t j = 0; j < n; j++ )
        {
            const Side& w = side[j];
            if( w.volume > 0 || std::find( k.mates.begin(), k.mates.end(), j ) != k.mates.end() || ( k.into != pOut && -w.volume >= dBest ) ) continue;
            int iInside = -1;
            for( const auto& o : k.on )
            {
                const SmPoint3d& p = o.second;
                double dTurns = 0;
                for( size_t t = 0; t + 2 < w.tri.size(); t += 3 )
                {
                    const SmVector3d a = w.tri[t] - p, b = w.tri[t + 1] - p, c = w.tri[t + 2] - p;
                    const double la = a.Length(), lb = b.Length(), lc = c.Length();
                    const double det = a.x * ( b.y * c.z - b.z * c.y ) - a.y * ( b.x * c.z - b.z * c.x ) + a.z * ( b.x * c.y - b.y * c.x );
                    dTurns += 2.0 * std::atan2( det, la * lb * lc + ( a.x * b.x + a.y * b.y + a.z * b.z ) * lc + ( b.x * c.x + b.y * c.y + b.z * c.z ) * la + ( c.x * a.x + c.y * a.y + c.z * a.z ) * lb );
                }
                dTurns = std::fabs( dTurns ) / ( 4.0 * SM_PI );
                if( dTurns < 0.1 ) { iInside = 0; break; }
                if( dTurns > 0.9 ) { iInside = 1; break; }
            }
            if( iInside < 0 ) return;
            if( iInside ) { k.into = w.into; dBest = -w.volume; }
        }
    }
    // solid or empty, from the outside in: the two sides of a face differ (or it isn't this kind of part)
    std::unordered_map<const SmRegion*, int> kind;
    kind[pOut] = 0;
    for( size_t lPass = 0; lPass <= r; lPass++ ) for( const Side& k : side ) for( size_t j : k.mates )
    {
        const auto a = kind.find( k.into ), b = kind.find( side[j].into );
        if( a != kind.end() && b != kind.end() ) { if( a->second == b->second ) return; }
        else if( a != kind.end() ) kind[side[j].into] = 1 - a->second;
    }
    if( kind.size() != r ) return;
    for( Side& k : side )
    {
        if( k.s->GetRegion() == k.into ) continue;
        k.s->GetRegion()->Remove( k.s );
        k.into->PostInsert( k.s );
    }
    // (a space's outer wall comes first in its list)
    for( Side& k : side ) if( k.volume < 0 ) k.into->SetList( k.s );
    for( ULONG i = 0; i < sRegions.GetSize(); i++ ) label( sRegions[i], kind[sRegions[i]] == 0 );
}

void wl_OnlyUnderTheFace( SmBrep* pBrep, ULONG lLeast ); // (SmMerge.cpp)
void wl_SettleRegions( SmBrep* pBrep ) { wl_SettleRegions( pBrep, false ); wl_OnlyUnderTheFace( pBrep, 256 ); }

/*******************************************************************//**
PURPOSE --- Boolean two objects.  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiBoolean
(
    SmBrep*  pBrep1,                  ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                  ///< [in ]: Pointer to second brep
    SmBooleanOperationType operation, ///< [in ]: specify boolean operation
    SmBrep*& rpResult                ///< [out]: Resulting SmBrep
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, operation, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
      SmApiDraw(pBrep1, &s_kBlue, 0, 1);
      SmApiDraw(pBrep2, &s_kGreen, 0, 1);
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( operation, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( operation, rpResult ) );
  }


#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBoolean

/*******************************************************************//**
PURPOSE --- Boolean Union two objects.  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiBooleanUnion
(
    SmBrep*  pBrep1,                  ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                  ///< [in ]: Pointer to second brep
    SmBrep*& rpResult                ///< [out]: Resulting SmBrep
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, SM_BO_UNION, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep1, &s_kBlue, 0, 1 );
    SmApiDraw( pBrep2, &s_kGreen, 0, 1 );
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( SM_BO_UNION, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( SM_BO_UNION, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }


#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE 


  return(SM_SUCCESS);

} // End SmApiBooleanUnion

/*******************************************************************//**
PURPOSE --- Boolean Union two objects.  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiBooleanDifference
(
    SmBrep*  pBrep1,                  ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                  ///< [in ]: Pointer to second brep
    SmBrep*& rpResult                ///< [out]: Resulting SmBrep
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, SM_BO_DIFFERENCE, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep1, &s_kBlue, 0, 1 );
    SmApiDraw( pBrep2, &s_kGreen, 0, 1 );
  }
#endif // SM_DEBUG_CODE 

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( SM_BO_DIFFERENCE, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( SM_BO_DIFFERENCE, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }


#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBooleanDifference

/*******************************************************************//**
PURPOSE --- Boolean Intersection two objects.  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiBooleanIntersection
(
    SmBrep*  pBrep1,                  ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                  ///< [in ]: Pointer to second brep
    SmBrep*& rpResult                ///< [out]: Resulting SmBrep
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, SM_BO_INTERSECTION, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep1, &s_kBlue, 0, 1 );
    SmApiDraw( pBrep2, &s_kGreen, 0, 1 );
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( SM_BO_INTERSECTION, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( SM_BO_INTERSECTION, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }


#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBooleanIntersection

/*******************************************************************//**
PURPOSE --- Boolean two objects and return intersection curves.

USAGE NOTES --- Same as SmApiBoolean but also returns the intersection
    curves computed during the merge.  Curves reference geometry owned
    by rpResult; they are valid as long as rpResult is alive.

***********************************************************************/
SmApiStatus SmApiBooleanWithCurves
(
    SmBrep*  pBrep1,                         ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                         ///< [in ]: Pointer to second brep
    SmBooleanOperationType operation,        ///< [in ]: specify boolean operation
    SmBrep*& rpResult,                       ///< [out]: Resulting SmBrep
    SmTArray<SmEdge*>& rIntersectionEdges   ///< [out]: Intersection edges from the boolean (on first brep)
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, operation, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
      SmApiDraw(pBrep1, &s_kBlue, 0, 1);
      SmApiDraw(pBrep2, &s_kGreen, 0, 1);
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( operation, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( operation, rpResult ) );
  }

  // Collect intersection edge pointers into the caller's array.
  // The SmEdge objects themselves live on rpResult's topology and
  // remain valid as long as rpResult is alive.  We return edges
  // (not bare curves) so callers can use SmEdge::GetInterval()
  // to obtain the trimmed parametric domain for tessellation.
  SmTArray<SmEdge*>& xsectEdges = sMerge.m_vEdges;
  for (ULONG i = 0; i < xsectEdges.GetSize(); ++i) {
    if (xsectEdges[i])
      rIntersectionEdges.Add(xsectEdges[i]);
  }

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBooleanWithCurves


/*******************************************************************//**
PURPOSE --- Boolean Merge two objects.  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiBooleanMerge
(
    SmBrep*  pBrep1,                  ///< [in ]: Pointer to primary brep
    SmBrep*  pBrep2,                  ///< [in ]: Pointer to second brep
    SmBrep*& rpResult                ///< [out]: Resulting SmBrep
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, SM_BO_MERGE, rpResult ) );

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep1, &s_kBlue, 0, 1 );
    SmApiDraw( pBrep2, &s_kGreen, 0, 1 );
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep1, pBrep2 );

  if(pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid())
  {
    SER( sMerge.ManifoldBoolean( SM_BO_MERGE, rpResult ) );
  }
  else
  {
    SER( sMerge.NonManifoldBoolean( SM_BO_MERGE, rpResult ) );
  }


#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBooleanMerge

/*******************************************************************//**
PURPOSE --- Apply one Boolean operation across a list of at least two Breps.

USAGE NOTES --- Inputs are consumed only after validation succeeds.

***********************************************************************/
SmApiStatus SmApiMergeBreps
(
    SmTArray<SmBrep*>& rBreps,         ///< [in/out]: Input Breps; consumed after validation
    SmBooleanOperationType lOperation, ///< [in ]: UNION, INTERSECTION, DIFFERENCE, or MERGE
    SmBrep*& rpResult                 ///< [out]: Resulting SmBrep; NULL on failure
)
{
  // The output is valid only on success.  Reject every unsafe list shape
  // before the debug draw or kernel has a chance to dereference/consume it.
  rpResult = NULL;
  ULONG lKernelOperation = 0;
  if (   !SmApiMergeBrepsInputsAreValid(rBreps)
      || !SmApiMergeBrepsKernelOperation(lOperation, lKernelOperation))
  {
    return SM_ERR_INVALID_INPUT;
  }

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    for(ULONG ii = 0; ii < rBreps.GetSize(); ii++)
    {
      SmApiDraw( rBreps[ii], &s_kBlue, 0, 1 );
    }
  }
#endif // SM_DEBUG_CODE

  SER( SmMerge::merge_breps( rBreps, lKernelOperation, rpResult ) );
  if (rpResult == NULL)
  {
    SER(SM_ERR);
  }

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiMergeBreps

/*******************************************************************//**
PURPOSE --- Perform a 2D Boolean operation on two Breps 

USAGE NOTES --- 
  Each Brep must have only one surface and it must be a plane
  The planar surfaces from each Brep must lie on the same infinite plane.
  Kernel failures are returned to the caller without assigning rpResult.

***********************************************************************/
SmApiStatus SmApiBoolean2d
(
  SmBrep*  pBrep1,                        ///< [in ]: Primary brep                                                  <br>
  SmBrep*  pBrep2,                        ///< [in ]: Second brep                                                   <br>
  Sm2DBooleanOperationType eOpType,       ///< [in ]: Operation Type                                                <br>
                                          ///<      : SM_2D_UNION,        = Union of 2D regions A and B             <br>
                                          ///<      : SM_2D_INTERSECTION, = Intersection of 2D regions A and B      <br>
                                          ///<      : SM_2D_DIFFERENCE,   = Difference - A minus B                  <br>
                                          ///<      : SM_2D_EXCLUSIVE_OR, = XOR = (A union B) - (A intersect B)     <br> 
                                          ///<      : SM_2D_MERGE         = Merge Operation  <br>                  <br>
  SmBrep*& rpResult                      ///< [out]: Resulting SmBrep                                              <br>
)
{
#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep1, &s_kBlue, 0, 1 );
    SmApiDraw( pBrep2, &s_kGreen, 0, 1 );
  }
#endif // SM_DEBUG_CODE

  SER( SmPrimitiveCreation::Boolean2D( pBrep1, pBrep2, eOpType, rpResult ) );

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kRed, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiBoolean2d


/*******************************************************************//**
PURPOSE --- Tesselate given brep.  

USAGE NOTES --- We could offer different ways to tessellate

***********************************************************************/
SmApiStatus SmApiTessellateBoundaries(
    SmBrep* pBrep,
    double dAngleTolDeg,
    SmTArray<SmPoint3d>& rPoints,
    SmTArray<ULONG>& rVertexCounts,
    SmTArray<SmEdge*>& rEdges)
{
    if (!pBrep)
    {
        rPoints.RemoveAll();
        rVertexCounts.RemoveAll();
        rEdges.RemoveAll();
        return SM_ERR_INVALID_INPUT;
    }
    return pBrep->TessellateBoundaries(dAngleTolDeg, rPoints, rVertexCounts, rEdges);
}

/****************************************************************************************
PURPOSE: Tessellate with the quality controls supplied as a struct.

NOTES: Rejects failed faces unless bAllowPartial is TRUE and pFailures or pReport is
       supplied. Output errors always fail. The caller owns successful output; errors
       leave it null. pFailures is cleared on entry and retained on error, using input
       GetFaces() indices.
****************************************************************************************/
SmApiStatus SmApiTessellate
(
    SmBrep* pBrep,                              ///< [in ]: Pointer to brep
    SmPolyBrep*& rpResult,                      ///< [out]: Resulting SmPolyBrep
    const SmTessellationParams& rParams,        ///< [in ]: Quality controls
    SmBoolean bAllowPartial,                    ///< [in ]: Retain partial meshes when some faces fail
    SmTArray<SmTessellationFailure>* pFailures, ///< [out]: First failure per original face
    SmTessellationReport* pReport               ///< [out]: Nonfatal output topology diagnostics
)
{
  const double dChordHeightTol     = rParams.dChordHeightTol;
  const double dCurveAngleTolDeg   = rParams.dCurveAngleTolDeg;
  const double dSurfaceAngleTolDeg = rParams.dSurfaceAngleTolDeg;
  double       dMaxEdgeLength      = rParams.dMaxEdgeLength;  // mutable: negative selects an auto cap below
  const double dMaxAspectRatio     = rParams.dMaxAspectRatio;
  rpResult = nullptr;
  SmBoolean rbFailedFaces = FALSE;
  SmTArray<SmTessellationFailure> failures;
  if (pReport) *pReport = SmTessellationReport();
  if (pFailures) pFailures->SetSize(0);
  if (bAllowPartial && !pFailures && !pReport)
  {
    SER_MSG(SM_ERR_INVALID_INPUT, _T("Partial tessellation requires per-face diagnostics"));
  }
#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE
  
  // Validate non-null input
  NER_MSG(pBrep, _T("Null Brep input"));

  // when asked - pick a max 3DEdge size from model size
  if(dMaxEdgeLength < 0.0)
  {
    SmExtent3d brepBBox;
    pBrep->CalculateBoundingBox( brepBBox );
    double size = brepBBox.GetSize().Length();
    if(size >= 1.0e15 || size <= 0.0) size = 1.0;
    dMaxEdgeLength = -0.025 * size * dMaxEdgeLength;
  }
  
  ULONG rlNumLamina = 0;
  SmStatus eStatus = pBrep->ConvertToPolyBrep( rpResult, 
                                              rbFailedFaces, 
                                              rlNumLamina, 
                                              dChordHeightTol, 
                                              dCurveAngleTolDeg,
                                              dSurfaceAngleTolDeg,
                                              dMaxEdgeLength, 
                                              dMaxAspectRatio,
                                              FALSE,
                                              FALSE,
                                              TRUE, FALSE, &failures, pReport);

  if (pFailures) *pFailures = failures;

  // Discard unusable or unrequested partial output.
  if (eStatus != SM_SUCCESS || (!failures.IsEmpty() && !bAllowPartial) || rpResult == nullptr)
  {
    if (rpResult)
    {
      rpResult->SetOKBackPtrs(FALSE);
      delete rpResult;
      rpResult = nullptr;
    }
    if (eStatus != SM_SUCCESS)
      return eStatus;
    SER_MSG(SM_ERR, _T("Tessellation failed to produce a complete mesh"));
  }

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( rpResult );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( pBrep, &s_kBlue, 1, 0 );
  }
#endif // SM_DEBUG_CODE

  return(eStatus);

} // End SmApiTessellate


/*******************************************************************//**
PURPOSE --- Project a brep onto a plane  

USAGE NOTES --- The result is an array of curves

***********************************************************************/
SmApiStatus SmApiProjectBrepOntoPlane
(
    SmBrep*  pBrep,                         ///< [in ]: Pointer to brep
    const SmVector3d& rPlanePt,             ///< [in ]: Point to define position of plane
    const SmVector3d& rPlaneNormal,         ///< [in ]: Normal to define direction of projection
    SmTArray<SmCurve*>& rProjectionCurves  ///< [out]: Resulting projected curves
)
{
#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE

  if( pBrep == NULL )
    return( SM_ERR_INVALID_INPUT );

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmVector3d sPlaneNormal = rPlaneNormal;
  if( sPlaneNormal.Unitize() != SM_SUCCESS )
    return( SM_ERR_INVALID_INPUT );

  SmExtent3d BBox;
  pBrep->CalculateBoundingBox( BBox );

  SmVector3d diagonal = BBox.GetSize();
  double length = diagonal.Length();

  SmVector3d x, y, z;
  sPlaneNormal.MakeUnitOrthoVectors( 0, x, y, z );

  SmPoint3d planeOrigin = BBox.GetMid() - sPlaneNormal * length;

  SmAxis2Placement plane;
  plane.SetCanonical( planeOrigin, y, z );

  SmAxis2Placement sInvertPlane;
  plane.Invert( sInvertPlane );

  double approxTol = length * 1.0e-6;
  approxTol = smos_Min( approxTol, pBrep->GetTolerance()*0.1 );
  double angleToleranceRadians = 10.0*SM_PI / 180.0;

  SmHCR sHCR( *pContext, pBrep, sInvertPlane, approxTol, angleToleranceRadians, TRUE, FALSE );
  SmApiStatus status = sHCR.ComputeGlobalVisibility();
  if(status != SM_SUCCESS)
  {
    return(status);
  }

  SmTArray<SmCurve*> sVisibleCrvs;
  sHCR.GetVisibleCurves( sVisibleCrvs );

  SmVector3d sDirection( -sPlaneNormal.x, -sPlaneNormal.y, -sPlaneNormal.z );
  const ULONG lSizeOnEntry = rProjectionCurves.GetSize();

  for(ULONG i = 0; i < sVisibleCrvs.GetSize(); i++)
  {
    SmCurve* pProjectedCurve = NULL;
    SmStatus projStat = sVisibleCrvs.GetAt( i )->CreatePlaneProjection( *pContext, SM_PT_PARALLEL, rPlanePt, sPlaneNormal, sDirection, pProjectedCurve );
    if( projStat != SM_SUCCESS )
    {
      // Drop this call's curves rather than return a partial projection.
      delete pProjectedCurve;
      for( ULONG jj = lSizeOnEntry; jj < rProjectionCurves.GetSize(); jj++ )
        delete rProjectionCurves[jj];
      rProjectionCurves.SetSize( lSizeOnEntry );
      return( projStat );
    }
    if(pProjectedCurve)
      rProjectionCurves.Add( pProjectedCurve );
  }


#ifdef SM_ASSERT_VALID
  for(ULONG ii = 0; ii < rProjectionCurves.GetSize(); ii++)
    SM_ASSERT_VALID( rProjectionCurves[ii] );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rProjectionCurves, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiProjectBrepOntoPlane

/*******************************************************************//**
PURPOSE --- Cut a brep with a plane  

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiCut
(
    SmBrep*  pBrep,                         ///< [in/out]: Pointer to brep
    const SmVector3d& rPlanePt,             ///< [in ]: Point to define position of plane
    const SmVector3d& rPlaneNormal         ///< [in ]: Normal to define direction of projection
)
{
#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE

  SmVector3d sPlaneNormal = rPlaneNormal;
  if( sPlaneNormal.Unitize() != SM_SUCCESS )
    return( SM_ERR_INVALID_INPUT );

  SmBrepCutting sCutting( pBrep );

  SmPlaneCutter sCutter( rPlanePt, sPlaneNormal );

  double dTol = pBrep->GetTolerance();
  SmApiStatus stat = sCutting.DoCut( &sCutter, dTol, TRUE );
  if(stat != SM_SUCCESS)
    return(stat);

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( pBrep, &s_kBlue, 1, 1 );
  }
#endif // SM_DEBUG_CODE



  return(SM_SUCCESS);

} // End SmApiCut

/*******************************************************************//**
PURPOSE --- Cut a brep with a projected curve 

USAGE NOTES --- 

***********************************************************************/
SmApiStatus SmApiProjectAndTrim
(
    SmBrep*  pBrep,                         ///< [in/out]: Pointer to brep
    SmBSplineCurve* rCurveToProject,        ///< [in ]: Curve to project onto brep
    const SmVector3d& rProjectionDir,       ///< [in ]: Normal to define direction of projection
    const SmPoint3d& rRefPt                ///< [in ]: Point to project onto brep that will be on the side to keep
)
{
  if(pBrep == NULL || rCurveToProject == NULL)
    return(SM_ERR_INVALID_INPUT);

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
    SmApiDraw( rCurveToProject, NULL, 0, 0 );

    SmPoint3d sStart, sEnd;
    rCurveToProject->GetEnds( sStart, sEnd );
    SmVector3d sDrawDir = rProjectionDir;
    SmApiDraw( sStart, sDrawDir, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE

  SmVector3d sProjectionDir = rProjectionDir;
  if( sProjectionDir.Unitize() != SM_SUCCESS )
    return( SM_ERR_INVALID_INPUT );

  // Keep the side of the projected loop that contains the caller's reference
  // point. SM_TT_KEEP_POINT only needs a point on the side to keep, which is
  // exactly what rRefPt is documented to be, so pass it through directly.
  SmApiStatus stat = pBrep->ProjectAndTrim( *rCurveToProject, sProjectionDir, rRefPt, SM_TT_KEEP_POINT, NULL, NULL, NULL );
  if( stat != SM_SUCCESS )
    return( stat );

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID 

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( pBrep, &s_kBlue, 1, 1 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiProjectAndTrim


/*******************************************************************//**
PURPOSE --- Determine the silhouette curves  

USAGE NOTES --- The result is an array of curves

***********************************************************************/
SmApiStatus SmApiCreateSilhouetteCurves
(
    SmBrep*  pBrep,                         ///< [in/out]: Pointer to brep
    const SmVector3d& rPlanePt,             ///< [in ]: Point to define position of plane
    const SmVector3d& rPlaneNormal,         ///< [in ]: Normal to define direction of projection
    SmTArray<SmCurve*>& rProjectionCurves  ///< [out]: Resulting projected curves
)
{
  (void)rPlanePt; // only referenced inside SM_DEBUG_CODE draw below
#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
    SmPoint3d sDrawPt = rPlanePt;
    SmVector3d sDrawNormal = rPlaneNormal;
    SmApiDraw( sDrawPt, sDrawNormal, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmVector3d sPlaneNormal = rPlaneNormal;
  if( sPlaneNormal.Unitize() != SM_SUCCESS )
    return( SM_ERR_INVALID_INPUT );

  SmExtent3d BBox;
  pBrep->CalculateBoundingBox( BBox );

  SmVector3d diagonal = BBox.GetSize();
  double length = diagonal.Length();

  double approxTol = length * 1.0e-4;
  double angleToleranceRadians = 10.0*SM_PI / 180.0;

  SmHCR sHCR( *pContext, pBrep, sPlaneNormal, approxTol, angleToleranceRadians, TRUE, FALSE );
  SmApiStatus stat = sHCR.ComputeGlobalVisibility();
  if(stat != SM_SUCCESS)
  {
    return(stat);
  }

  SmTArray<SmCurve*> sHcrCurves;
  sHCR.GetVisibleCurves( sHcrCurves );

  ULONG lStartSize = rProjectionCurves.GetSize();
  SER( SmApiAddCurveOutputSlots(rProjectionCurves, sHcrCurves.GetSize()) );
  for( ULONG ii = 0; ii < sHcrCurves.GetSize(); ii++ )
  {
    SmCurve*& pCopy = rProjectionCurves[lStartSize + ii];
    SmStatus copyStat = sHcrCurves[ii]->Copy( *pContext, pCopy );
    if( copyStat != SM_SUCCESS || pCopy == NULL )
    {
      for( ULONG jj = lStartSize; jj < rProjectionCurves.GetSize(); jj++ )
        delete rProjectionCurves[jj];
      rProjectionCurves.SetSize( lStartSize );
      return ( copyStat != SM_SUCCESS ) ? copyStat : SM_ERR;
    }
  }

#ifdef SM_ASSERT_VALID
  for(ULONG ii = 0; ii < rProjectionCurves.GetSize(); ii++)
    SM_ASSERT_VALID( rProjectionCurves[ii] );
#endif // SM_ASSERT_VALID

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rProjectionCurves, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE


  return(SM_SUCCESS);

} // End SmApiCreateSilhouetteCurves

/*******************************************************************//**
PURPOSE --- Project a curve onto the faces of a brep, returning the 3d
            projection curves.

USAGE NOTES --- Append newly allocated curves on success; the caller owns
                them. Leave rCurves3d unchanged on failure, including when
                the projection produces no curves.
***********************************************************************/
SmApiStatus SmApiProjectCurve
(
    SmBrep* pBrep,                       ///< [in ]: Pointer to brep
    SmBSplineCurve* pCurveToProject,     ///< [in ]: Pointer to curve to project
    const SmVector3d& projectionVector,        ///< [in ]: Projection Vector
    SmTArray<SmCurve*> & rCurves3d      ///< [in/out]: Projection curves appended on success; unchanged on failure
)
{
  if(pBrep == NULL || pCurveToProject == NULL)
    return(SM_ERR_INVALID_INPUT);

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
    SmApiDraw( pCurveToProject, NULL, 0, 0 );

    SmPoint3d sStart, sEnd;
    pCurveToProject->GetEnds( sStart, sEnd );
    SmApiDraw( sStart, projectionVector, NULL, 0, 0 );
  }
#endif // SM_DEBUG_CODE

  const SmContext* pContext = SmApiGetOrCreateContext();

  // The kernel resets its output array. Keep caller-owned curves out of it.
  SmTArray<SmCurve*> sProjectedCurves;
  SmObjsDelete<SmCurve*> cleanupCurves(&sProjectedCurves);
  SmApiStatus stat = pBrep->CreateParallelProjectionCurves( *pContext, *pCurveToProject,
          projectionVector, NULL, NULL, NULL, &sProjectedCurves, NULL, NULL );

  // check result
  if(stat != SM_SUCCESS || sProjectedCurves.GetSize() == 0)
    return ( stat != SM_SUCCESS ) ? stat : SM_ERR;

  const ULONG lStartSize = rCurves3d.GetSize();
  SER( SmApiAddCurveOutputSlots(rCurves3d, sProjectedCurves.GetSize()) );
  for( ULONG ii = 0; ii < sProjectedCurves.GetSize(); ++ii )
    rCurves3d[lStartSize + ii] = sProjectedCurves[ii];
  cleanupCurves.Clear();

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rCurves3d, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE

  return(SM_SUCCESS);

} // End SmApiProjectCurve

/*******************************************************************//**
PURPOSE --- Stitch all edges of a brep

USAGE NOTES --- 
***********************************************************************/
SmApiStatus SmApiStitch
(
    SmBrep* pBrep                          ///< [in ]: Pointer to brep                                             <br>
)
{
  if(pBrep == NULL)
    return(SM_ERR_INVALID_INPUT);

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE

  pBrep->StitchAndOrient();

  // Check manifold?

  return SM_SUCCESS;

} // End SmStitch

/*******************************************************************//**
PURPOSE ---

USAGE NOTES --- 
***********************************************************************/
SmApiStatus SmApiStitch
(
    SmBrep* pBrep,                     ///< [in ]: Pointer to brep                                             <br>
    SmFace* pFaceToStitch             ///< [in ]: Pointer to curve to project                                 <br>
)
{
  if(pBrep == NULL || pFaceToStitch == NULL )
    return(SM_ERR_INVALID_INPUT);

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( pBrep, NULL, 1, 1 );
    SmApiDraw( pFaceToStitch, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE 


  ULONG  lNumEdgesStitched;
  double dMaxVertGap;
  double dMaxEdgeGap;
  double dMinUnstitchedVertGap;
  double dMinUnstitchedEdgeGap;

  const SmContext* pContext = SmApiGetOrCreateContext();

  SmMerge sMerge( *pContext, pBrep, NULL );

  return sMerge.MergeAddedFace( pFaceToStitch, lNumEdgesStitched, dMaxVertGap, dMaxEdgeGap, dMinUnstitchedVertGap, dMinUnstitchedEdgeGap  );

} // End SmApiStitch

/*******************************************************************//**
PURPOSE --- Sweep a set of curves along a vector creating a brep  

NOTES --- 

***********************************************************************/   
SmApiStatus SmApiCreateLinearSweep
( 
    const SmTArray<SmCurve*>& rCurvesToSweep,  ///< [in ]: Curves to sweep
    const SmVector3d& rSweepDir,               ///< [in ]: Sweep direction
    double dSweepDist,                   ///< [in ]: Sweep distance
    SmBoolean bCapEnds,                  ///< [in ]: Cap the ends of the result
    SmBrep*& rpResult                   ///< [out]: Resulting SmBrep
)
{
    rpResult = NULL;

 #if SM_DEBUG_CODE
SmBoolean bDebugMe = FALSE ;
    if( bDebugMe  ) {
        SmApiDraw( rCurvesToSweep, NULL, 1, 1 );
       
        SmPoint3d sStart, sEnd;
        rCurvesToSweep[0]->GetEnds( sStart, sEnd );
        SmApiDraw( sStart, rSweepDir, NULL, 0, 0 );
    }
#endif // SM_DEBUG_CODE
    
    SmContext* pContext = SmApiGetOrCreateContext();

    // Sweep copies of the inputs: CreateLinearSweep consumes the curves.
    SmTArray<SmCurve*> sCurveCopies;
    SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurvesToSweep, sCurveCopies ) );

    SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

    SmPrimitiveCreation pPrimitive( pBrep->GetInfiniteRegion(), 0, true );
    SER( pPrimitive.CreateLinearSweep( sCurveCopies, rSweepDir, dSweepDist, 1, bCapEnds ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID

    sBrepCleanup.Clear();
    rpResult = pBrep;

#if SM_DEBUG_CODE
    if( bDebugMe  ) {
        SmApiDraw( rpResult, NULL, 0, 0 );
    }
#endif // SM_DEBUG_CODE

    return( SM_SUCCESS );

} // end SmApiCreateLinearSweep


/*******************************************************************//**
PURPOSE --- Revolve a set of curves creating a brep  

NOTES --- 

***********************************************************************/   
SmApiStatus SmApiCreateRotationalSweep
( 
    const SmTArray<SmCurve*>& rCurvesToSweep,  ///< [in ]: Curves to sweep
    const SmPoint3d& rBasePt,                  ///< [in ]: Base point of axis
    const SmVector3d& rAxis,                   ///< [in ]: Direction of axis
    double dAngleDeg,                    ///< [in ]: Angle of rotation
    SmBoolean bCapEnds,                  ///< [in ]: Cap the ends of the result
    SmBrep*& rpResult                   ///< [out]: Resulting SmBrep
)
{
    rpResult = NULL;

#if SM_DEBUG_CODE
    SmBoolean bDebugMe = FALSE;
    if( bDebugMe  ) {
        SmApiDraw( rCurvesToSweep, NULL, 1, 1 );
        SmApiDraw( rBasePt, rAxis, NULL, 0, 0 );
    }
#endif // SM_DEBUG_CODE
    
    SmContext* pContext = SmApiGetOrCreateContext();

    // Sweep copies of the inputs: CreateRotationalSweep consumes the curves.
    SmTArray<SmCurve*> sCurveCopies;
    SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurvesToSweep, sCurveCopies ) );

    SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

    SmPrimitiveCreation pPrimitive( pBrep->GetInfiniteRegion(), 0, true );
    SER( pPrimitive.CreateRotationalSweep( sCurveCopies, rBasePt, rAxis, dAngleDeg, 1, bCapEnds ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID

    sBrepCleanup.Clear();
    rpResult = pBrep;

#if SM_DEBUG_CODE
    if( bDebugMe  ) {
        SmApiDraw( rpResult, &s_kBlue, 0, 0 );
    }
#endif // SM_DEBUG_CODE

    return( SM_SUCCESS );

} // end SmApiCreateRotationalSweep


/*******************************************************************//**
PURPOSE --- Sweep (Extrude) a set of curves using a draft angle (taper)  

NOTES --- 

***********************************************************************/   
SmApiStatus SmApiCreateDraftSweep
(
    const SmTArray<SmCurve*>& rCurvesToSweep, ///< [in ]: Curves to sweep
    double dHeight,                     ///< [in ]: Height of sweep or extrusion
    double dAngleDeg,                   ///< [in ]: Draft Angle
    SmBoolean bCornerType,              ///< [in ]: 0 = SM_OC_LINEAR_EXTENSION, 1 = SM_OC_FILLET_CORNER
    int iCapEnds,                       ///< [in ]: 0 = none, 1 = at curves, 2 = at offset, 3 = both ends
    SmBrep*& rpResult                  ///< [out]: Resulting SmBrep
)
{
    rpResult = NULL;

#if SM_DEBUG_CODE
  SmBoolean bDebugMe = FALSE;
  if(bDebugMe)
  {
    SmApiDraw( rCurvesToSweep, NULL, 1, 1 );
  }
#endif // SM_DEBUG_CODE

  SmContext* pContext = SmApiGetOrCreateContext();

  // Sweep copies of the inputs: CreateTaperExtrude consumes the curves.
  SmTArray<SmCurve*> sCurveCopies;
  SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurvesToSweep, sCurveCopies ) );

  SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

  // Let CreateTaperExtrude compute normal
  SmVector3d sCrvNormal( 0, 0, 0 );

  SmPrimitiveCreation pPrimitive( pBrep->GetInfiniteRegion(), 0, true );

  if(bCornerType == 0)
  {
    SER( pPrimitive.CreateTaperExtrude( sCurveCopies, dHeight, dAngleDeg, iCapEnds, sCrvNormal, SM_OC_LINEAR_EXTENSION ) );
  }
  else
  {
    SER( pPrimitive.CreateTaperExtrude( sCurveCopies, dHeight, dAngleDeg, iCapEnds, sCrvNormal, SM_OC_FILLET_CORNER ) );
  }

#ifdef SM_ASSERT_VALID
  SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID

  sBrepCleanup.Clear();
  rpResult = pBrep;

#if SM_DEBUG_CODE
  if(bDebugMe)
  {
    SmApiDraw( rpResult, &s_kBlue, 0, 0 );
  }
#endif // SM_DEBUG_CODE

  return(SM_SUCCESS);
} // End SmApiCreateDraftSweep

/*******************************************************************//**
PURPOSE ---   

NOTES --- 

***********************************************************************/
SmApiStatus SmApiCreatePipeSweep
(
    double              dPipeRadius,    ///< [in ]: Radius                                             <br>
    SmBSplineCurve    * pPathCurve,     ///< [in ]: Path Curve                                         <br>
    SmBoolean           bCapEnds,       ///< [in ]: 
    SmBrep*&            rpResult       ///< [out]: Resulting SmBrep                                          <br>
)
{

    if( pPathCurve == NULL || dPipeRadius <= 0.0 )
        return SM_ERR_INVALID_INPUT;

    SmBrep* pBrep = new (*SmApiGetOrCreateContext()) SmBrep();

    SmTArray<SmFace*> sStartFaces, sSideFaces, sEndFaces;
    SmPrimitiveCreation sPC( pBrep->GetInfiniteRegion(), 0, true );
    SmStatus stat = sPC.CreatePipeSweep(
        dPipeRadius, pPathCurve, 0.0, bCapEnds, FALSE,
        sStartFaces, sSideFaces, sEndFaces );

    if( stat != SM_SUCCESS )
    {
        delete pBrep;
        rpResult = NULL;
        return stat;
    }

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    rpResult = pBrep;
    return SM_SUCCESS;
} // End SmApiCreatePipeSweep

/*******************************************************************//**
PURPOSE --- Sweep profile boundary curves along a planar path.

NOTES --- Closed profile loops use even/odd nesting.  An open path with
  both endpoint caps, or a closed path, classifies a completed manifold
  boundary as a nested solid.  Other open-path cap selections leave sheet
  or open-shell geometry.  Tangent-discontinuous joins use sharp, mitered
  transitions rather than inserted rounded corners.
***********************************************************************/
SmApiStatus SmApiCreateSweepAlongPlanarPath
( 
    SmTArray<SmCurve*>& rProfileCurves, ///< [in ]: Profile boundary curves                                 <br>
    SmTArray<SmCurve*>& rPathCurves,    ///< [in ]: Ordered, endpoint-connected open or closed planar path    <br>
    SmBoolean           bMoveProfile,   ///< [in ]: Anchor profile center (TRUE) or first point (FALSE)       <br>
                                        ///<        to the path start                                         <br>
    int iCapEnds,                       ///< [in ]: 0 = none, 1 = profile/start, 2 = far/path, 3 = both ends; <br>
                                        ///<        ignored for closed paths; other values return             <br>
                                        ///<        SM_ERR_INVALID_INPUT                                      <br>
    SmBrep*& rpResult                  ///< [out]: New SmBrep; inputs unchanged; NULL on failure             <br>
)
{
    rpResult = NULL;

    if( rProfileCurves.GetSize() == 0 || rPathCurves.GetSize() == 0 )
        return SM_ERR_INVALID_INPUT;
    if( iCapEnds < 0 || iCapEnds > 3 )
        return SM_ERR_INVALID_INPUT;

    SmBrep* pBrep = NULL;
    double dTol = SM_ZONE_TOL_3D;
    SmBoolean bCapStart = ( iCapEnds & 1 ) ? TRUE : FALSE;
    SmBoolean bCapEnd = ( iCapEnds & 2 ) ? TRUE : FALSE;

    SmStatus stat = SmPrimitiveCreation::CreateSweepAlongPlanarPath(
        *SmApiGetOrCreateContext(),
        rProfileCurves,
        rPathCurves,
        dTol,
        bCapStart,
        bCapEnd,
        bMoveProfile,
        pBrep );

    if( stat != SM_SUCCESS || pBrep == NULL )
    {
        delete pBrep;
        return ( stat != SM_SUCCESS ) ? stat : SM_ERR;
    }

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    rpResult = pBrep;

    return SM_SUCCESS;
} // End SmApiCreateSweepAlongPlanarPath


/*******************************************************************//**
PURPOSE --- Full curve sweep with scale reference, scale curve, and options

NOTES ---   Wraps SmPrimitiveCreation::CreateCurveSweep
***********************************************************************/
SmApiStatus SmApiCreateCurveSweep
(
    SmTArray<SmCurve*>& rProfileCurves,
    SmBSplineCurve* pPathCurve,
    SmBSplineCurve* pScaleReference,
    SmBSplineCurve* pScaleCurve,
    SmSweepOptions* pOptions,
    SmBrep*& rpResult,
    SmTArray<SmFace*>* pOptStartFaces,
    SmTArray<SmFace*>* pOptSideFaces,
    SmTArray<SmFace*>* pOptEndFaces
)
{
    rpResult = NULL;

    if( rProfileCurves.GetSize() < 1 || !pPathCurve )
        return SM_ERR_INVALID_INPUT;

    SmSweepOptions sDefaultOptions;
    if( !pOptions )
        pOptions = &sDefaultOptions;

    rpResult = new (*SmApiGetOrCreateContext()) SmBrep();

    SmTArray<SmFace*> sStartFaces, sSideFaces, sEndFaces;

    SmPrimitiveCreation sPC( rpResult->GetInfiniteRegion() );
    const SmStatus eSweepStat = sPC.CreateCurveSweep( rProfileCurves, pPathCurve, pScaleReference, pScaleCurve,
                               SM_ZONE_TOL_3D, pOptions, sStartFaces, sSideFaces, sEndFaces );
    if( eSweepStat != SM_SUCCESS )
    {
        // Do not hand back a half-built Brep. The kernel works on copies of
        // the input curves, so the Brep owns nothing of the caller's.
        delete rpResult;
        rpResult = NULL;
        SER( eSweepStat );
    }

    if( pOptStartFaces ) *pOptStartFaces = sStartFaces;
    if( pOptSideFaces  ) *pOptSideFaces  = sSideFaces;
    if( pOptEndFaces   ) *pOptEndFaces   = sEndFaces;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiCreateCurveSweep

/*******************************************************************//**
PURPOSE --- Sweep from existing face topology along a path

NOTES ---   Wraps SmPrimitiveCreation::CreateCurveSweepFromFaces
***********************************************************************/
SmApiStatus SmApiCreateCurveSweepFromFaces
(
    SmTArray<SmFace*>& rFaces,
    SmBSplineCurve* pPathCurve,
    SmBSplineCurve* pScaleReference,
    SmBSplineCurve* pScaleCurve,
    SmSweepOptions* pOptions,
    SmBrep*& rpResult,
    SmTArray<SmFace*>* pOptStartFaces,
    SmTArray<SmFace*>* pOptSideFaces,
    SmTArray<SmFace*>* pOptEndFaces
)
{
    rpResult = NULL;

    if( rFaces.GetSize() < 1 || !pPathCurve )
        return SM_ERR_INVALID_INPUT;

    SmSweepOptions sDefaultOptions;
    if( !pOptions )
        pOptions = &sDefaultOptions;

    rpResult = new (*SmApiGetOrCreateContext()) SmBrep();

    SmTArray<SmFace*> sStartFaces, sSideFaces, sEndFaces;

    SmPrimitiveCreation sPC( rpResult->GetInfiniteRegion() );
    const SmStatus eSweepStat = sPC.CreateCurveSweepFromFaces( rFaces, pPathCurve, pScaleReference, pScaleCurve,
                                        SM_ZONE_TOL_3D, pOptions, sStartFaces, sSideFaces, sEndFaces );
    if( eSweepStat != SM_SUCCESS )
    {
        // Do not hand back a half-built Brep. The kernel works on copies of
        // the input curves, so the Brep owns nothing of the caller's.
        delete rpResult;
        rpResult = NULL;
        SER( eSweepStat );
    }

    if( pOptStartFaces ) *pOptStartFaces = sStartFaces;
    if( pOptSideFaces  ) *pOptSideFaces  = sSideFaces;
    if( pOptEndFaces   ) *pOptEndFaces   = sEndFaces;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiCreateCurveSweepFromFaces

/*******************************************************************//**
PURPOSE --- Sweep from existing edge topology along a path

NOTES ---   Wraps SmPrimitiveCreation::CreateCurveSweepFromEdges
***********************************************************************/
SmApiStatus SmApiCreateCurveSweepFromEdges
(
    SmTArray<SmEdge*>& rEdges,
    SmBSplineCurve* pPathCurve,
    SmBSplineCurve* pScaleReference,
    SmBSplineCurve* pScaleCurve,
    SmSweepOptions* pOptions,
    SmBrep*& rpResult,
    SmTArray<SmFace*>* pOptStartFaces,
    SmTArray<SmFace*>* pOptSideFaces,
    SmTArray<SmFace*>* pOptEndFaces
)
{
    rpResult = NULL;

    if( rEdges.GetSize() < 1 || !pPathCurve )
        return SM_ERR_INVALID_INPUT;

    SmSweepOptions sDefaultOptions;
    if( !pOptions )
        pOptions = &sDefaultOptions;

    rpResult = new (*SmApiGetOrCreateContext()) SmBrep();

    SmTArray<SmFace*> sStartFaces, sSideFaces, sEndFaces;

    SmPrimitiveCreation sPC( rpResult->GetInfiniteRegion() );
    const SmStatus eSweepStat = sPC.CreateCurveSweepFromEdges( rEdges, pPathCurve, pScaleReference, pScaleCurve,
                                        SM_ZONE_TOL_3D, pOptions, sStartFaces, sSideFaces, sEndFaces );
    if( eSweepStat != SM_SUCCESS )
    {
        // Do not hand back a half-built Brep. The kernel works on copies of
        // the input curves, so the Brep owns nothing of the caller's.
        delete rpResult;
        rpResult = NULL;
        SER( eSweepStat );
    }

    if( pOptStartFaces ) *pOptStartFaces = sStartFaces;
    if( pOptSideFaces  ) *pOptSideFaces  = sSideFaces;
    if( pOptEndFaces   ) *pOptEndFaces   = sEndFaces;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiCreateCurveSweepFromEdges

/*******************************************************************//**
PURPOSE --- Taper extrude with offset corner type control

NOTES ---   Wraps SmPrimitiveCreation::CreateTaperExtrude
***********************************************************************/
SmApiStatus SmApiCreateTaperExtrude
(
    const SmTArray<SmCurve*>& rCurves,
    double dHeight,
    double dDraftAngleDeg,
    int iEndCaps,
    SmBoolean bFilletCorner,
    SmBrep*& rpResult
)
{
    rpResult = NULL;
    if( rCurves.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    SmContext* pContext = SmApiGetOrCreateContext();

    // Sweep copies of the inputs: CreateTaperExtrude consumes the curves.
    SmTArray<SmCurve*> sCurveCopies;
    SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurves, sCurveCopies ) );

    SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

    SmVector3d sNormal(0,0,0);
    SmOffsetCornerType eCorner = bFilletCorner ? SM_OC_FILLET_CORNER : SM_OC_LINEAR_EXTENSION;

    SmPrimitiveCreation sPC( pBrep->GetInfiniteRegion() );
    SER( sPC.CreateTaperExtrude( sCurveCopies, dHeight, dDraftAngleDeg, iEndCaps, sNormal, eCorner ) );

    sBrepCleanup.Clear();
    rpResult = pBrep;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiCreateTaperExtrude

/*******************************************************************//**
PURPOSE --- Linear sweep with repetitions (repeat end-to-end)

NOTES ---   Exposes nRepetitions parameter from SmPrimitiveCreation::CreateLinearSweep
***********************************************************************/
SmApiStatus SmApiCreateLinearSweepWithRepetitions
(
    const SmTArray<SmCurve*>& rCurvesToSweep,
    const SmVector3d& rSweepDir,
    double dSweepDist,
    ULONG nRepetitions,
    SmBoolean bCapEnds,
    SmBrep*& rpResult
)
{
    rpResult = NULL;
    if( rCurvesToSweep.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    SmContext* pContext = SmApiGetOrCreateContext();

    // Sweep copies of the inputs: CreateLinearSweep consumes the curves.
    SmTArray<SmCurve*> sCurveCopies;
    SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurvesToSweep, sCurveCopies ) );

    SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

    SmPrimitiveCreation sPC( pBrep->GetInfiniteRegion() );
    SER( sPC.CreateLinearSweep( sCurveCopies, rSweepDir, dSweepDist, nRepetitions, bCapEnds ) );

    sBrepCleanup.Clear();
    rpResult = pBrep;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiCreateLinearSweepWithRepetitions

/*******************************************************************//**
PURPOSE --- Rotational sweep with repetitions (repeat end-to-end)

NOTES ---   Exposes nRepetitions parameter from SmPrimitiveCreation::CreateRotationalSweep
***********************************************************************/
SmApiStatus SmApiCreateRotationalSweepWithRepetitions
(
    const SmTArray<SmCurve*>& rCurvesToSweep,
    const SmPoint3d& rBasePt,
    const SmVector3d& rAxis,
    double dAngleDeg,
    ULONG nRepetitions,
    SmBoolean bCapEnds,
    SmBrep*& rpResult
)
{
    rpResult = NULL;
    if( rCurvesToSweep.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    SmContext* pContext = SmApiGetOrCreateContext();

    // Sweep copies of the inputs: CreateRotationalSweep consumes the curves.
    SmTArray<SmCurve*> sCurveCopies;
    SER( SmApiCopyCurvesForConsumingSweep( *pContext, rCurvesToSweep, sCurveCopies ) );

    SmBrep* pBrep = new (*pContext) SmBrep();
    SmObjDelete sBrepCleanup( pBrep );

    SmPrimitiveCreation sPC( pBrep->GetInfiniteRegion() );
    SER( sPC.CreateRotationalSweep( sCurveCopies, rBasePt, rAxis, dAngleDeg, nRepetitions, bCapEnds ) );

    sBrepCleanup.Clear();
    rpResult = pBrep;

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiCreateRotationalSweepWithRepetitions

/*******************************************************************//**
PURPOSE --- Verify a non-manifold sweep selection references only live topology
            owned by the Brep being swept

NOTES ---   A null entry is dereferenced unconditionally by the sweep helpers, an
            entry owned by another Brep is swept into pBrepToSweep and silently
            corrupts it, and a handle left over from an earlier mutation is freed
            memory. Reject all three before anything is touched.

            IsLiveTopologyMember, not GetBrep(): it compares pointer identity
            against the Brep's live topology lists and never dereferences the
            candidate, so it is safe on a stale or already-freed handle. Testing
            pItem->GetBrep() would take the use-after-free path this guard exists
            to prevent. It also returns FALSE for null, covering that case too.
***********************************************************************/
template<class TOPOLOGY>
static SmBoolean smApiSweepSelectionIsOwnedBy( const SmTArray<TOPOLOGY*>* pSelection, const SmBrep* pBrepToSweep )
{
    if( !pSelection )
        return TRUE;

    for( ULONG ii = 0; ii < pSelection->GetSize(); ++ii )
    {
        if( !pBrepToSweep->IsLiveTopologyMember( (*pSelection)[ii] ) )
            return FALSE;
    }

    return TRUE;

} // smApiSweepSelectionIsOwnedBy

/*******************************************************************//**
PURPOSE --- Non-manifold translational sweep of faces/edges/vertices

NOTES ---   Wraps SmTopologySweep::DoSweep with SmTranslationalSweepGeometry
***********************************************************************/
SmApiStatus SmApiNonManifoldSweep
(
    SmBrep* pBrepToSweep,
    SmBrep* pRegionBrep,
    const SmVector3d& rSweepDir,
    double dSweepDist,
    SmBoolean bDoStitching,
    SmBoolean bDoMerge,
    SmTArray<SmFace*>* pOptFaces,
    SmTArray<SmEdge*>* pOptEdges,
    SmTArray<SmVertex*>* pOptVertices
)
{
    if( !pBrepToSweep )
        return SM_ERR_INVALID_INPUT;

    // A distinct target Brep splits the operation: the sweep helpers build the new
    // topology in pRegionBrep while the stitch/orient pass, the validation below and
    // the Python return value all use pBrepToSweep, so the call reports success with
    // the result in neither Brep coherently. Reject it here rather than expose that.
    // SmTopologySweep::DoSweep still offers the capability to kernel callers.
    if( pRegionBrep && pRegionBrep != pBrepToSweep )
        return SM_ERR_INVALID_INPUT;

    // A null, foreign or stale handle crashes or silently corrupts pBrepToSweep
    // below. These are rejected caller arguments, like a distinct pRegionBrep.
    if(    !smApiSweepSelectionIsOwnedBy( pOptFaces,    pBrepToSweep )
        || !smApiSweepSelectionIsOwnedBy( pOptEdges,    pBrepToSweep )
        || !smApiSweepSelectionIsOwnedBy( pOptVertices, pBrepToSweep ) )
        return SM_ERR_INVALID_INPUT;

    SmVector3d sSweepVec = rSweepDir;
    if( sSweepVec.Unitize() != SM_SUCCESS )
        return SM_ERR_INVALID_INPUT;
    sSweepVec = sSweepVec * dSweepDist;

    SmTranslationalSweepGeometry sSweepGeom( sSweepVec );
    SmTopologySweep sSweep( sSweepGeom, bDoStitching, FALSE, FALSE, bDoMerge );

    SmRegion* pRegion = pBrepToSweep->GetInfiniteRegion();

    SER( sSweep.DoSweep( pBrepToSweep, pRegion,
                         pOptFaces, pOptEdges, pOptVertices,
                         NULL, NULL, NULL ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrepToSweep );
#endif

    return SM_SUCCESS;

} // SmApiNonManifoldSweep

/*******************************************************************//**
PURPOSE --- Non-manifold rotational sweep of faces/edges/vertices

NOTES ---   Wraps SmTopologySweep::DoSweep with SmRotationalSweepGeometry
***********************************************************************/
SmApiStatus SmApiNonManifoldRotationalSweep
(
    SmBrep* pBrepToSweep,
    SmBrep* pRegionBrep,
    const SmPoint3d& rBasePt,
    const SmVector3d& rAxis,
    double dAngleDeg,
    SmBoolean bDoStitching,
    SmBoolean bDoMerge,
    SmTArray<SmFace*>* pOptFaces,
    SmTArray<SmEdge*>* pOptEdges,
    SmTArray<SmVertex*>* pOptVertices
)
{
    if( !pBrepToSweep )
        return SM_ERR_INVALID_INPUT;

    // A distinct target Brep splits the operation: the sweep helpers build the new
    // topology in pRegionBrep while the stitch/orient pass, the validation below and
    // the Python return value all use pBrepToSweep, so the call reports success with
    // the result in neither Brep coherently. Reject it here rather than expose that.
    // SmTopologySweep::DoSweep still offers the capability to kernel callers.
    if( pRegionBrep && pRegionBrep != pBrepToSweep )
        return SM_ERR_INVALID_INPUT;

    // A null, foreign or stale handle crashes or silently corrupts pBrepToSweep
    // below. These are rejected caller arguments, like a distinct pRegionBrep.
    if(    !smApiSweepSelectionIsOwnedBy( pOptFaces,    pBrepToSweep )
        || !smApiSweepSelectionIsOwnedBy( pOptEdges,    pBrepToSweep )
        || !smApiSweepSelectionIsOwnedBy( pOptVertices, pBrepToSweep ) )
        return SM_ERR_INVALID_INPUT;

    SmRotationalSweepGeometry sSweepGeom( rBasePt, rAxis, dAngleDeg, SM_ZONE_TOL_3D );
    SmTopologySweep sSweep( sSweepGeom, bDoStitching, FALSE, FALSE, bDoMerge );

    SmRegion* pRegion = pBrepToSweep->GetInfiniteRegion();

    SER( sSweep.DoSweep( pBrepToSweep, pRegion,
                         pOptFaces, pOptEdges, pOptVertices,
                         NULL, NULL, NULL ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrepToSweep );
#endif

    return SM_SUCCESS;

} // SmApiNonManifoldRotationalSweep

/*******************************************************************//**
PURPOSE --- Boolean with full SmMergeOptions control

NOTES ---   Wraps SmMerge with SmMergeOptions for cookie cutter, imprinting, etc.
***********************************************************************/
SmApiStatus SmApiBooleanWithOptions
(
    SmBrep* pBrep1,
    SmBrep* pBrep2,
    SmBooleanOperationType eOperation,
    SmBoolean bCookieCutter,
    SmBoolean bImprinting,
    SmBoolean bBooleanPostProcess,
    SmBoolean bImprintAndClassifyFaces,
    SmBoolean bKeepOtherBrep,
    SmBrep*& rpResult
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, eOperation, rpResult ) );
    const SmContext* pContext = SmApiGetOrCreateContext();
    SmMergeOptions sOptions( bCookieCutter, bImprinting, bBooleanPostProcess,
                             bImprintAndClassifyFaces, bKeepOtherBrep );

    SmMerge sMerge( *pContext, pBrep1, pBrep2, 0, 0, &sOptions );

    if( pBrep1->IsManifoldSolid() && pBrep2->IsManifoldSolid() )
    {
        SER( sMerge.ManifoldBoolean( eOperation, rpResult ) );
    wl_SettleRegions( rpResult );   // WASMLib
    }
    else
    {
        SER( sMerge.NonManifoldBoolean( eOperation, rpResult ) );
    }

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiBooleanWithOptions

/*******************************************************************//**
PURPOSE --- Non-manifold boolean operation

NOTES ---   Directly calls SmMerge::NonManifoldBoolean
***********************************************************************/
SmApiStatus SmApiNonManifoldBoolean
(
    SmBrep* pBrep1,
    SmBrep* pBrep2,
    SmBooleanOperationType eOperation,
    SmBrep*& rpResult
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, eOperation, rpResult ) );
    const SmContext* pContext = SmApiGetOrCreateContext();
    SmMerge sMerge( *pContext, pBrep1, pBrep2 );
    SER( sMerge.NonManifoldBoolean( eOperation, rpResult ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiNonManifoldBoolean

/*******************************************************************//**
PURPOSE --- Piecewise merge without deleting the other Brep

NOTES ---   Wraps SmMerge::PiecewiseMerge
***********************************************************************/
SmApiStatus SmApiPiecewiseMerge
(
    SmBrep* pBrep1,
    SmBrep* pBrep2,
    SmBoolean bCreateNewBrepsForFaces,
    SmBrep*& rpResult
)
{
    SER( SmApiValidateBooleanOperands( pBrep1, pBrep2, SM_BO_PARTIAL_MERGE, rpResult ) );
    const SmContext* pContext = SmApiGetOrCreateContext();
    SmMerge sMerge( *pContext, pBrep1, pBrep2 );
    SER( sMerge.PiecewiseMerge( NULL, FALSE, bCreateNewBrepsForFaces, rpResult ) );

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiPiecewiseMerge

/*******************************************************************//**
PURPOSE --- Boolean between two lists of breps/surfaces

NOTES ---   Wraps SmMerge::BooleanLists
***********************************************************************/
SmApiStatus SmApiBooleanLists
(
    const SmTArray<SmBrep*>& rBreps1,
    const SmTArray<SmSurface*>& rSurfaces1,
    const SmTArray<SmBrep*>& rBreps2,
    const SmTArray<SmSurface*>& rSurfaces2,
    int operation,
    SmTArray<SmBrep*>& rResultBreps,
    SmTArray<SmSurface*>& rResultSurfaces
)
{
    SmContext* pContext = SmApiGetOrCreateContext();

    SER( SmMerge::BooleanLists( pContext, rBreps1, rSurfaces1, rBreps2, rSurfaces2,
                                operation, rResultBreps, rResultSurfaces ) );

    return SM_SUCCESS;

} // SmApiBooleanLists

/*******************************************************************//**
PURPOSE --- CSG tree boolean operations via postfix notation

NOTES ---   Wraps SmMerge::BooleanTrees
***********************************************************************/
SmApiStatus SmApiBooleanTrees
(
    SmTArray<SmBrep*>& rBreps,
    SmTArray<long>& rPostFixTrees
)
{
    SER( SmMerge::BooleanTrees( rBreps, rPostFixTrees ) );

    return SM_SUCCESS;

} // SmApiBooleanTrees

/*******************************************************************//**
PURPOSE --- Fillet specified edges with same radius and cross-section type

NOTES ---   Wraps SmFilletExecutive::SetFilletParameters + DoFillet
***********************************************************************/
SmApiStatus SmApiFilletEdges
(
    SmBrep* pBrep,
    SmTArray<SmEdge*>& rEdges,
    double dRadius,
    ULONG lXSectType,
    ULONG lContinuity,
    double dThumbweight
)
{
    if( !pBrep || rEdges.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    if( !SmFilletExecutive::IsRadiusSupported( dRadius, pBrep->GetTolerance() ) )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmFilletSurfaceGeneratorType eFSGType = SM_FSG_CIRCULAR;
    if( lXSectType == 0 ) eFSGType = SM_FSG_LINEAR;
    else if( lXSectType == 2 ) eFSGType = SM_FSG_BLEND_CURVE;

    SmFilletExecutive sFilExec( *pContext, pBrep );
    sFilExec.SetDoGlobalMerge( TRUE );

    SER( sFilExec.SetFilletParameters( pBrep, rEdges,
                                       eFSGType, SM_FS_CONST_RADIUS,
                                       dRadius, NULL,
                                       -1.0, -1.0, -1.0, -1.0,
                                       lContinuity, dThumbweight ) );

    SER( sFilExec.DoFillet() );

    pBrep->StitchAndOrient();

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiFilletEdges

/*******************************************************************//**
PURPOSE --- Fillet edges with different radius/type per edge

NOTES ---   Wraps per-edge SetFilletParameters overload
***********************************************************************/
SmApiStatus SmApiFilletEdgesPerEdge
(
    SmBrep* pBrep,
    SmTArray<SmEdge*>& rEdges,
    SmTArray<double>& rRadii,
    SmTArray<SmFilletSurfaceGeneratorType>& rXSectTypes,
    ULONG lContinuity,
    double dThumbweight
)
{
    if( !pBrep || rEdges.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    if( rRadii.GetSize() != rEdges.GetSize() || rXSectTypes.GetSize() != rEdges.GetSize() )
        return SM_ERR_INVALID_INPUT;

    for( ULONG i = 0; i < rRadii.GetSize(); i++ )
        if( !SmFilletExecutive::IsRadiusSupported( rRadii[i], pBrep->GetTolerance() ) )
            return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmTArray<SmFilletSolverType> sRadiusTypes;
    for( ULONG i = 0; i < rEdges.GetSize(); i++ )
        sRadiusTypes.Add( SM_FS_CONST_RADIUS );

    SmFilletExecutive sFilExec( *pContext, pBrep );
    sFilExec.SetDoGlobalMerge( TRUE );

    SER( sFilExec.SetFilletParameters( pBrep, rEdges,
                                       rXSectTypes, sRadiusTypes,
                                       rRadii, NULL,
                                       -1.0, -1.0, -1.0, -1.0,
                                       lContinuity, dThumbweight ) );

    SER( sFilExec.DoFillet() );

    pBrep->StitchAndOrient();

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiFilletEdgesPerEdge

/*******************************************************************//**
PURPOSE --- Variable-radius fillet (linear law from start to end radius)

NOTES ---   Creates SmLinearFilletLaw and uses SetFilletParameters
***********************************************************************/
SmApiStatus SmApiVariableRadiusFillet
(
    SmBrep* pBrep,
    SmTArray<SmEdge*>& rEdges,
    double dStartRadius,
    double dEndRadius,
    ULONG lXSectType,
    ULONG lContinuity
)
{
    if( !pBrep || rEdges.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    if(    !SmFilletExecutive::IsRadiusSupported( dStartRadius, pBrep->GetTolerance() )
        || !SmFilletExecutive::IsRadiusSupported( dEndRadius,   pBrep->GetTolerance() ) )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmFilletSurfaceGeneratorType eFSGType = SM_FSG_CIRCULAR;
    if( lXSectType == 0 ) eFSGType = SM_FSG_LINEAR;
    else if( lXSectType == 2 ) eFSGType = SM_FSG_BLEND_CURVE;

    SmLinearFilletLaw sLaw( dStartRadius, dEndRadius );

    SmFilletExecutive sFilExec( *pContext, pBrep );
    sFilExec.SetDoGlobalMerge( TRUE );

    SER( sFilExec.SetFilletParameters( pBrep, rEdges,
                                       eFSGType, SM_FS_VARIABLE_RADIUS,
                                       dStartRadius, &sLaw,
                                       -1.0, -1.0, -1.0, -1.0,
                                       lContinuity ) );

    SER( sFilExec.DoFillet() );

    pBrep->StitchAndOrient();

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiVariableRadiusFillet

/*******************************************************************//**
PURPOSE --- Fillet between two arbitrary surfaces

NOTES ---   Wraps SmFilletExecutive::SurfaceSurfaceFillet
***********************************************************************/
SmApiStatus SmApiSurfaceSurfaceFillet
(
    SmSurface* pSurface1,
    SmSurface* pSurface2,
    double dRadius1,
    double dRadius2,
    double dTolerance,
    SmBrep*& rpResult,
    ULONG lXSectType,
    SmBoolean bMirror,
    SmBoolean bComplement
)
{
    if( !pSurface1 || !pSurface2 )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmBrep* pTempBrep1 = NULL;
    SmBrep* pTempBrep2 = NULL;
    if( !pSurface1->GetFace() )
    {
        pTempBrep1 = new(*pContext) SmBrep();
        SmFace* pFace1 = NULL;
        SmStatus faceStat = pTempBrep1->CreateFaceFromSurface( pSurface1,
            pSurface1->GetNaturalUVDomain(), pFace1 );
        if( faceStat != SM_SUCCESS || pFace1 == NULL )
        {
            pSurface1->SetOwner( NULL );
            delete pTempBrep1;
            return faceStat != SM_SUCCESS ? faceStat : SM_ERR;
        }
    }
    if( !pSurface2->GetFace() )
    {
        pTempBrep2 = new(*pContext) SmBrep();
        SmFace* pFace2 = NULL;
        SmStatus faceStat = pTempBrep2->CreateFaceFromSurface( pSurface2,
            pSurface2->GetNaturalUVDomain(), pFace2 );
        if( faceStat != SM_SUCCESS || pFace2 == NULL )
        {
            if( pTempBrep1 ) { pSurface1->SetOwner( NULL ); delete pTempBrep1; }
            pSurface2->SetOwner( NULL );
            delete pTempBrep2;
            return faceStat != SM_SUCCESS ? faceStat : SM_ERR;
        }
    }

    SmFilletExecutive sFilExec( *pContext );
    SmStatus stat = sFilExec.SurfaceSurfaceFillet( *pContext, pSurface1, pSurface2,
                                        dRadius1, dRadius2, dTolerance,
                                        rpResult, lXSectType, 0.1,
                                        SM_BT_MAXIMAL, 0,
                                        bMirror, bComplement );

    if( pTempBrep1 )
    {
        pSurface1->SetOwner( NULL );
        delete pTempBrep1;
        pTempBrep1 = NULL;
    }
    if( pTempBrep2 )
    {
        pSurface2->SetOwner( NULL );
        delete pTempBrep2;
        pTempBrep2 = NULL;
    }

    if( stat != SM_SUCCESS )
        return stat;

#ifdef SM_ASSERT_VALID
    if( rpResult )
        SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiSurfaceSurfaceFillet

/*******************************************************************//**
PURPOSE --- Get preview fillet surfaces without executing the fillet

NOTES ---   Sets up fillet then calls GetPreviewFilletSurfaces
***********************************************************************/
SmApiStatus SmApiFilletPreview
(
    SmBrep* pBrep,
    SmTArray<SmEdge*>& rEdges,
    double dRadius,
    SmTArray<SmSurface*>& rPreviewSurfaces
)
{
    if( !pBrep || rEdges.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmFilletExecutive sFilExec( *pContext, pBrep );

    SER( sFilExec.SetFilletParameters( pBrep, rEdges,
                                       SM_FSG_CIRCULAR, SM_FS_CONST_RADIUS,
                                       dRadius, NULL,
                                       -1.0, -1.0, -1.0, -1.0 ) );

    SER( sFilExec.GetPreviewFilletSurfaces( rPreviewSurfaces ) );

    return SM_SUCCESS;

} // SmApiFilletPreview

/*******************************************************************//**
PURPOSE --- Fillet edges with bevel corners at specified vertices

NOTES ---   Sets bevel on SmFilletCorner objects at requested vertices
***********************************************************************/
SmApiStatus SmApiSetBevelCorners
(
    SmBrep* pBrep,
    SmTArray<SmEdge*>& rEdges,
    double dRadius,
    SmTArray<SmVertex*>& rBevelVertices
)
{
    if( !pBrep || rEdges.GetSize() < 1 )
        return SM_ERR_INVALID_INPUT;

    if( !SmFilletExecutive::IsRadiusSupported( dRadius, pBrep->GetTolerance() ) )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SmFilletExecutive sFilExec( *pContext, pBrep );
    sFilExec.SetDoGlobalMerge( TRUE );

    SER( sFilExec.SetFilletParameters( pBrep, rEdges,
                                       SM_FSG_CIRCULAR, SM_FS_CONST_RADIUS,
                                       dRadius, NULL,
                                       -1.0, -1.0, -1.0, -1.0 ) );

    SER( sFilExec.CreateFilletCorners() );

    for( ULONG i = 0; i < rBevelVertices.GetSize(); i++ )
    {
        SER( sFilExec.SetBevelCorner( rBevelVertices[i] ) );
    }

    SER( sFilExec.DoFilleting() );

    pBrep->StitchAndOrient();

#ifdef SM_ASSERT_VALID
    SM_ASSERT_VALID( pBrep );
#endif

    return SM_SUCCESS;

} // SmApiSetBevelCorners

/*******************************************************************//**
PURPOSE --- Full ShellBrep with face selection and options

NOTES ---   Wraps the ownership-reporting SmOffsetExecutive::ShellBrep overload
***********************************************************************/
SmApiStatus SmApiShellBrepFull
(
    const SmBrep* pBrep,
    double dOffsetDistance,
    SmBoolean bDoExtendedOffset,
    SmBoolean bDoSelfInt,
    SmBoolean bCreateOffsetSolid,
    const SmTArray<const SmFace*>& rFacesToShell,
    SmBrep*& rpResult
)
{
    rpResult = NULL;

    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    // The kernel shell operation consumes, returns, or retains its input on
    // different paths.  The public API is pure, so validate the selected
    // faces before copying and run the kernel only on private working data.
    SmTArray<SmFace*> sSourceFaces;
    pBrep->GetFaces( sSourceFaces );
    for( ULONG ii = 0; ii < rFacesToShell.GetSize(); ii++ )
    {
        const SmFace* pFace = rFacesToShell[ii];
        SmBoolean bFaceIsFromSource = FALSE;
        for( ULONG jj = 0; jj < sSourceFaces.GetSize(); jj++ )
        {
            if( sSourceFaces[jj] == pFace )
            {
                bFaceIsFromSource = TRUE;
                break;
            }
        }
        if( pFace == NULL || !bFaceIsFromSource )
            return SM_ERR_INVALID_INPUT;
    }

    SmCopyBrepMap sOriginalToCopyMap;
    SmBrep* pWorkingBrep = new (*pContext) SmBrep( *pBrep, NULL, &sOriginalToCopyMap );
    if( pWorkingBrep == NULL )
        return SM_ERR;
    SmObjDelete sWorkingBrepCleanup( pWorkingBrep );

    SmTArray<SmFace*> sWorkingFaces;
    for( ULONG ii = 0; ii < rFacesToShell.GetSize(); ii++ )
    {
        // SmCopyBrepMap's read-only lookup retains a legacy mutable key type.
        SmTopology* pMappedTopology = sOriginalToCopyMap.GetAt(
            SM_CONST_CAST(SmFace*, rFacesToShell[ii]) );
        if( pMappedTopology == NULL || !pMappedTopology->IsKindOf( SmFace_TYPE ) )
            return SM_ERR;
        sWorkingFaces.Add( (SmFace*)pMappedTopology );
    }

    SmBrep* pWorkingResult = NULL;
    SmBoolean bInputOwnershipTransferred = FALSE;
    SmStatus eStat = SmOffsetExecutive::ShellBrep(
        *pContext, pWorkingBrep, dOffsetDistance,
        bDoExtendedOffset, bDoSelfInt, bCreateOffsetSolid,
        sWorkingFaces, pWorkingResult, bInputOwnershipTransferred );

    if( bInputOwnershipTransferred || pWorkingResult == pWorkingBrep )
        sWorkingBrepCleanup.Clear();

    if( eStat != SM_SUCCESS )
        { SER( eStat ); }

    if( pWorkingResult == NULL )
        return SM_ERR;

    rpResult = pWorkingResult;

#ifdef SM_ASSERT_VALID
    if( rpResult )
        SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiShellBrepFull

/*******************************************************************//**
PURPOSE --- Full OffsetBrep with extended offset and self-intersection options

NOTES ---   Wraps SmOffsetExecutive::OffsetBrep
***********************************************************************/
SmApiStatus SmApiOffsetBrepFull
(
    SmBrep* pBrep,
    double dOffsetDistance,
    SmBoolean bDoExtendedOffset,
    SmBoolean bDoSelfInt,
    SmBrep*& rpResult
)
{
    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    const SmContext* pContext = SmApiGetOrCreateContext();

    SER( SmOffsetExecutive::OffsetBrep( *pContext, pBrep, dOffsetDistance,
                                        bDoExtendedOffset, bDoSelfInt,
                                        rpResult ) );

#ifdef SM_ASSERT_VALID
    if( rpResult )
        SM_ASSERT_VALID( rpResult );
#endif

    return SM_SUCCESS;

} // SmApiOffsetBrepFull

/*******************************************************************//**
PURPOSE --- Goal-directed stitching into a solid

NOTES ---   Wraps SmStitch::StitchIntoSolid
***********************************************************************/
SmApiStatus SmApiStitchIntoSolid
(
    SmBrep* pBrep,
    SmBoolean& rbProducesASolid,
    ULONG& rlStitchedEdges,
    double& rdMaxVertexGap,
    double& rdMaxEdgeGap
)
{
    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    SER( SmStitch::StitchIntoSolid( pBrep, rbProducesASolid,
                                    rlStitchedEdges, rdMaxVertexGap, rdMaxEdgeGap ) );

    return SM_SUCCESS;

} // SmApiStitchIntoSolid

/*******************************************************************//**
PURPOSE --- Goal-directed stitching into a shell

NOTES ---   Wraps SmStitch::StitchIntoShell
***********************************************************************/
SmApiStatus SmApiStitchIntoShell
(
    SmBrep* pBrep,
    SmBoolean& rbShellIsWellFormed,
    double dMaxStitchingRatio,
    ULONG& rlStitchedEdges,
    double& rdMaxVertexGap,
    double& rdMaxEdgeGap
)
{
    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    SER( SmStitch::StitchIntoShell( pBrep, rbShellIsWellFormed, dMaxStitchingRatio,
                                    rlStitchedEdges, rdMaxVertexGap, rdMaxEdgeGap ) );

    return SM_SUCCESS;

} // SmApiStitchIntoShell

/*******************************************************************//**
PURPOSE --- Orient face normals consistently

NOTES ---   Wraps SmStitch::UnifyNormals
***********************************************************************/
SmApiStatus SmApiUnifyNormals
(
    SmBrep* pBrep,
    SmFace* pStartFace,
    ULONG lNumSamples,
    SmTArray<SmFace*>& rFlippedFaces
)
{
    if( !pBrep || !pStartFace )
        return SM_ERR_INVALID_INPUT;

    double dTol = pBrep->GetTolerance();
    SmStitchCallback sCallback;
    SmStitch sStitch( sCallback, dTol );

    SER( sStitch.UnifyNormals( pBrep, pStartFace, lNumSamples, rFlippedFaces ) );

    return SM_SUCCESS;

} // SmApiUnifyNormals

/*******************************************************************//**
PURPOSE --- Face-pair stitching

NOTES ---   Wraps SmStitch::DoSimpleFaceStitch
***********************************************************************/
SmApiStatus SmApiSimpleFaceStitch
(
    SmBrep* pBrep,
    const SmTArray<SmFace*>& rFacesToKeep,
    const SmTArray<SmFace*>& rFacesToDelete,
    ULONG& rlStitchedEdges,
    double& rdMaxVertexGap,
    double& rdMaxEdgeGap
)
{
    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    double dTol = pBrep->GetTolerance();
    SmStitchCallback sCallback;
    SmStitch sStitch( sCallback, dTol );

    SER( sStitch.DoSimpleFaceStitch( pBrep, rFacesToKeep, rFacesToDelete,
                                     rdMaxVertexGap, rdMaxEdgeGap, rlStitchedEdges ) );

    return SM_SUCCESS;

} // SmApiSimpleFaceStitch

/*******************************************************************//**
PURPOSE --- Advanced stitch with all SmStitch options exposed

NOTES ---   squeeze small edges, split edges at vertices, laminar sliver
            removal, manifold solid mode control
***********************************************************************/
SmApiStatus SmApiStitchAdvanced
(
    SmBrep* pBrep,
    double dStitchTol3d,
    SmBoolean bSqueezeSmallEdges,
    SmBoolean bSplitEdgesWithVertices,
    SmBoolean bMakingManifoldSolid,
    SmBoolean bRemoveLaminarSlivers,
    ULONG& rlStitchedEdges,
    ULONG& rlLaminaEdges,
    double& rdMaxVertexGap,
    double& rdMaxEdgeGap
)
{
    if( !pBrep )
        return SM_ERR_INVALID_INPUT;

    SmStitchCallback sCallback;
    SmStitch sStitch( sCallback, dStitchTol3d );

    sStitch.m_bSqueezeSmallEdges      = bSqueezeSmallEdges;
    sStitch.m_bSplitEdgesWithVertices = bSplitEdgesWithVertices;
    sStitch.m_bMakingManifoldSolid    = bMakingManifoldSolid;
    sStitch.m_bRemoveLaminarSlivers   = bRemoveLaminarSlivers;

    SER( sStitch.DoStitching( pBrep, NULL, NULL,
                              rlStitchedEdges, rlLaminaEdges,
                              rdMaxVertexGap, rdMaxEdgeGap ) );

    return SM_SUCCESS;

} // SmApiStitchAdvanced


/*******************************************************************//**
PURPOSE --- Replace analytic / periodic surfaces with NURBS in place.

NOTES   --- No-op on already-NURBS surfaces. Analytic surfaces, lines and
            circles are copied exactly; offset surfaces and other edge
            curves are approximated. Face UV trim curves are removed.
***********************************************************************/
SmApiStatus SmApiTurnToNurbs
(
    SmBrep*  pBrep                         ///< [in/out]: Pointer to brep                                              <br>
)
{
    if( pBrep == NULL )
        return SM_ERR_INVALID_INPUT;

    SmStatus stat = pBrep->TurnToNURBS();

#ifdef SM_ASSERT_VALID
    if( stat == SM_SUCCESS )
        SM_ASSERT_VALID( pBrep );
#endif // SM_ASSERT_VALID

    return stat;

} // SmApiTurnToNurbs
