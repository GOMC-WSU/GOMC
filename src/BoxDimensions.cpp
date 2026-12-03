/******************************************************************************
GPU OPTIMIZED MONTE CARLO (GOMC) Copyright (C) GOMC Group
A copy of the MIT License can be found in License.txt with this program or at
<https://opensource.org/licenses/MIT>.
******************************************************************************/
#include "BoxDimensions.h"
#include "CellList.h"

#include "GeomLib.h"
#include "MoveConst.h" //For cutoff-related fail condition

using namespace geom;

void BoxDimensions::Init(config_setup::RestartSettings const &restart,
                         config_setup::Volume const &confVolume,
                         pdb_setup::Cryst1 const &cryst, Forcefield const &ff) {
  for (uint b = 0; b < BOX_TOTAL; b++) {
    rCut[b] = std::max(ff.rCut, ff.rCutCoulomb[b]);
    rCutSq[b] = rCut[b] * rCut[b];
    minVol[b] = 8.0 * rCutSq[b] * rCut[b] + 0.001;
    if (restart.enable && cryst.hasVolume[b]) {
      axis = cryst.axis;
      double alpha = cos(cryst.cellAngle[b][0] * M_PI / 180.0);
      double beta = cos(cryst.cellAngle[b][1] * M_PI / 180.0);
      double gamma = cos(cryst.cellAngle[b][2] * M_PI / 180.0);
      if (float(cryst.cellAngle[b][0]) == 90.0)
        alpha = 0.0;
      if (float(cryst.cellAngle[b][1]) == 90.0)
        beta = 0.0;
      if (float(cryst.cellAngle[b][2]) == 90.0)
        gamma = 0.0;
      double cosBSq = beta * beta;
      double cosGSq = gamma * gamma;
      double temp = (alpha - beta * gamma) / (sqrt(1.0 - cosGSq));
      cellBasis[b].Set(0, 1.0, 0.0, 0.0);
      cellBasis[b].Set(1, gamma, sqrt(1.0 - cosGSq), 0.0);
      cellBasis[b].Set(2, beta, temp, sqrt(1.0 - cosBSq - temp * temp));
      cellBasis[b].Scale(0, axis.Get(b).x);
      cellBasis[b].Scale(1, axis.Get(b).y);
      cellBasis[b].Scale(2, axis.Get(b).z);
    } else if (restart.enable && cryst.hasCellBasis[b]) {
      cryst.cellBasis[b].CopyRange(cellBasis[b], 0, 0, 3);
    } else if (confVolume.hasVolume) {
      confVolume.axis[b].CopyRange(cellBasis[b], 0, 0, 3);
    } else {
      fprintf(
          stderr,
          "Error: Cell Basis not specified in XSC, PDB, or in.conf files.\n");
      exit(EXIT_FAILURE);
    }

    // Print Box dimension info
    printf("%s %-d: %-25s %7.3f %7.3f %7.3f\n", "Info: Box ", b,
           " Periodic Cell Basis 1", cellBasis[b].Get(0).x,
           cellBasis[b].Get(0).y, cellBasis[b].Get(0).z);
    printf("%s %-d: %-25s %7.3f %7.3f %7.3f\n", "Info: Box ", b,
           " Periodic Cell Basis 2", cellBasis[b].Get(1).x,
           cellBasis[b].Get(1).y, cellBasis[b].Get(1).z);
    printf("%s %-d: %-25s %7.3f %7.3f %7.3f\n", "Info: Box ", b,
           " Periodic Cell Basis 3", cellBasis[b].Get(2).x,
           cellBasis[b].Get(2).y, cellBasis[b].Get(2).z);

    axis.Set(b, cellBasis[b].Length(0), cellBasis[b].Length(1),
             cellBasis[b].Length(2));

    if (axis.Get(b).Min() < 2.0 * rCut[b]) {
      printf(
          "Error: Cutoff value is larger than half of minimum BOX%d length!\n",
          b);
      exit(EXIT_FAILURE);
    }
    //
    // Report the cell grid with the rest of the box geometry.
    //
    // It belongs here rather than with the cell list: it is decided by the
    // box edges and this box's cutoff and by nothing else, and both are known
    // at this point -- including on a restart, where the cell basis comes
    // from the XSC and the one in the control file is ignored. The cell list
    // is not built until System::Init, long after the setup header has been
    // printed.
    //
    // Which pair-search path the energy kernels take follows directly from
    // this, so it is worth stating rather than leaving to be inferred from
    // the box size and the cutoff. See CellList::EdgeCellsFor.
    //
    {
      const XYZ side = axis.Get(b);
      const int ex = CellList::EdgeCellsFor(side.x, rCut[b]);
      const int ey = CellList::EdgeCellsFor(side.y, rCut[b]);
      const int ez = CellList::EdgeCellsFor(side.z, rCut[b]);
      printf("%s %-d: %-25s %d x %d x %d, spacing %.3f x %.3f x %.3f A "
             "(cutoff %.3f A)\n",
             "Info: Box ", b, " Cell grid", ex, ey, ez, side.x / ex,
             side.y / ey, side.z / ez, rCut[b]);
      printf("%s %-d: %-25s %s\n\n", "Info: Box ", b, " Pair search",
             (ex == 3 && ey == 3 && ez == 3)
                 ? "whole box -- cell list not used"
                 : "cell list");
    }

    // Find Cosine Angle of alpha, beta and gamma
    cosAngle[b][0] = Dot(cellBasis[b].Get(1), cellBasis[b].Get(2)) /
                     (axis.Get(b).y * axis.Get(b).z);
    cosAngle[b][1] = Dot(cellBasis[b].Get(0), cellBasis[b].Get(2)) /
                     (axis.Get(b).x * axis.Get(b).z);
    cosAngle[b][2] = Dot(cellBasis[b].Get(0), cellBasis[b].Get(1)) /
                     (axis.Get(b).x * axis.Get(b).y);

    volume[b] = axis.x[b] * axis.y[b] * axis.z[b];
    volInv[b] = 1.0 / volume[b];

    // normalizing unitcell
    for (uint i = 0; i < 3; i++) {
      cellBasis[b].Set(i, cellBasis[b].Get(i).Normalize());
    }
  }

  axis.CopyRange(halfAx, 0, 0, BOX_TOTAL);
  halfAx.ScaleRange(0, BOX_TOTAL, 0.5);

  for (uint b = 0; b < BOX_TOTAL; b++) {
    // check to see if initial box size is cubic or not
    cubic[b] = ((axis.x[b] == axis.y[b]) && (axis.y[b] == axis.z[b]));
    // check to see if box is orthogonal or not
    orthogonal[b] = ((cosAngle[b][0] == 0.0) && (cosAngle[b][1] == 0.0) &&
                     (cosAngle[b][2] == 0.0));
  }
  constArea = confVolume.cstArea;
}

uint BoxDimensions::ShiftVolume(BoxDimensions &newDim, XYZ &scale, const uint b,
                                const double delta) const {
  uint rejectState = mv::fail_state::NO_FAIL;
  double newVolume = volume[b] + delta;
  newDim.SetVolume(b, newVolume);

  // If move would shrink any box axis to be less than 2 * rCut[b], then
  // automatically reject to prevent errors.
  if ((newDim.halfAx.x[b] < rCut[b] || newDim.halfAx.y[b] < rCut[b] ||
       newDim.halfAx.z[b] < rCut[b] || newVolume < minVol[b])) {
    std::cout << "WARNING!!! Box " << b
              << " shrunk below 2*Rcut! Auto-rejecting!\n";
    std::cout << "Volume was reduced from " << volume[b] << " to " << newVolume
              << "\n";
    std::cout << "Old Axis Dimensions: " << axis.Get(b) << "\n";
    std::cout << "New Axis Dimensions: " << newDim.GetAxis(b) << "\n";
    std::cout << "Exiting!\n";
    exit(EXIT_FAILURE);
  }
  scale = newDim.axis.Get(b) / axis.Get(b);

  return rejectState;
}

uint BoxDimensions::ExchangeVolume(BoxDimensions &newDim, XYZ *scale,
                                   const double transfer,
                                   const uint *box) const {
  uint state = mv::fail_state::NO_FAIL;
  double vTot = GetTotVolume(box[0], box[1]);

  newDim.SetVolume(box[0], volume[box[0]] + transfer);
  newDim.SetVolume(box[1], vTot - newDim.volume[box[0]]);

  // If move would shrink any box axis to be less than 2 * rcut, then
  // automatically reject to prevent errors.
  for (uint i = 0; i < 2; i++) {
    uint b = box[i];
    scale[b] = newDim.axis.Get(b) / axis.Get(b);
    if ((newDim.halfAx.x[b] < rCut[b] || newDim.halfAx.y[b] < rCut[b] ||
         newDim.halfAx.z[b] < rCut[b] || newDim.volume[b] < minVol[b])) {
      std::cout << "WARNING!!! Box " << b
                << " shrunk below 2*Rcut! Auto-rejecting!\n";
      std::cout << "Volume was reduced from " << volume[b] << " to "
                << newDim.volume[b] << "\n";
      std::cout << "Old Axis Dimensions: " << axis.Get(b) << "\n";
      std::cout << "New Axis Dimensions: " << newDim.GetAxis(b) << "\n";
      std::cout << "Exiting!\n";
      exit(EXIT_FAILURE);
    }
  }
  return state;
}

BoxDimensions::BoxDimensions(BoxDimensions const &other)
    : axis(other.axis), halfAx(other.halfAx), constArea(other.constArea) {
  for (uint b = 0; b < BOX_TOTAL; ++b) {
    cellBasis[b] = XYZArray(3);
    other.cellBasis[b].CopyRange(cellBasis[b], 0, 0, 3);
    volume[b] = other.volume[b];
    volInv[b] = other.volInv[b];
    rCut[b] = other.rCut[b];
    rCutSq[b] = other.rCutSq[b];
    minVol[b] = other.minVol[b];
    cubic[b] = other.cubic[b];
    orthogonal[b] = other.orthogonal[b];
    for (int i = 0; i < 3; ++i) {
      cosAngle[b][i] = other.cosAngle[b][i];
    }
  }
}

BoxDimensions &BoxDimensions::operator=(BoxDimensions const &other) {
  for (uint b = 0; b < BOX_TOTAL; ++b) {
    other.cellBasis[b].CopyRange(cellBasis[b], 0, 0, 3);
    volume[b] = other.volume[b];
    volInv[b] = other.volInv[b];
    rCut[b] = other.rCut[b];
    rCutSq[b] = other.rCutSq[b];
    minVol[b] = other.minVol[b];
    cubic[b] = other.cubic[b];
    orthogonal[b] = other.orthogonal[b];
    for (int i = 0; i < 3; ++i) {
      cosAngle[b][i] = other.cosAngle[b][i];
    }
  }
  other.axis.CopyRange(axis, 0, 0, BOX_TOTAL);
  other.halfAx.CopyRange(halfAx, 0, 0, BOX_TOTAL);
  constArea = other.constArea;
  return *this;
}

bool BoxDimensions::operator==(BoxDimensions const &other) {
  bool result = true;
  for (uint b = 0; b < BOX_TOTAL; ++b) {
    result &= (cellBasis[b] == other.cellBasis[b]);
    result &= (volume[b] == other.volume[b]);
    result &= (volInv[b] == other.volInv[b]);
    result &= (rCut[b] == other.rCut[b]);
    result &= (rCutSq[b] == other.rCutSq[b]);
    result &= (cubic[b] == other.cubic[b]);
    result &= (orthogonal[b] = other.orthogonal[b]);
    for (uint i = 0; i < 3; i++) {
      result &= (cosAngle[b][i] == other.cosAngle[b][i]);
    }
  }
  result &= (axis == other.axis);
  result &= (halfAx == other.halfAx);
  result &= (constArea == other.constArea);
  return result;
}

double BoxDimensions::GetTotVolume(const uint b1, const uint b2) const {
  return (volume[b1] + volume[b2]);
}

void BoxDimensions::SetVolume(const uint b, const double vol) {
  if (constArea) {
    double ratio = vol / volume[b];
    axis.Scale(b, 1.0, 1.0, ratio);
    halfAx.Scale(b, 1.0, 1.0, ratio);
  } else {
    double ratio = cbrt(vol / volume[b]);
    axis.Scale(b, ratio);
    halfAx.Scale(b, ratio);
  }
  volume[b] = vol;
  volInv[b] = 1.0 / vol;
}

void BoxDimensions::WrapPBC(double &x, double &y, double &z,
                            const uint b) const {
  WrapPBC(x, axis.x[b]);
  WrapPBC(y, axis.y[b]);
  WrapPBC(z, axis.z[b]);
}

void BoxDimensions::WrapPBC(double &x, double &y, double &z, const uint b,
                            const bool &pbcX, const bool &pbcY,
                            const bool &pbcZ) const {
  if (pbcX) {
    WrapPBC(x, axis.x[b]);
  }
  if (pbcY) {
    WrapPBC(y, axis.y[b]);
  }
  if (pbcZ) {
    WrapPBC(z, axis.z[b]);
  }
}

void BoxDimensions::UnwrapPBC(double &x, double &y, double &z, const uint b,
                              XYZ const &ref) const {
  UnwrapPBC(x, ref.x, axis.x[b], halfAx.x[b]);
  UnwrapPBC(y, ref.y, axis.y[b], halfAx.y[b]);
  UnwrapPBC(z, ref.z, axis.z[b], halfAx.z[b]);
}

//
// Note, here we can't do the fabs trick as we need to know which end
// to wrap on.
//
double BoxDimensions::WrapPBC(double &v, const double ax) const {
  // assert(v < 2*ax);

  // if ( v > ax ) //if +, wrap out to low end
  //   v -= ax;
  // else if ( v < 0 ) //if -, wrap to high end
  //   v += ax;
  //
  // Inspired by :
  // http://graphics.stanford.edu/~seander/bithacks.html#ConditionalNegate
  //
#ifdef NO_BRANCHING_WRAP
  // Inspired by :
  // http://graphics.stanford.edu/~seander/bithacks.html#ConditionalNegate
  //
  // Advantages:
  // No branching
  //
  // Disadvantages:
  // Sometimes a couple of extra ops or a couple of extra compares.
  if (
    bool negate = (v > ax);
    double vNeg = v + (ax ^ -negate) + negate;
    return (std::fabs(v - halfAx) > halfAx) ? v : vNeg;
#else
  // Note: testing shows that it's most efficient to negate if true.
  // Source:
  // http://jacksondunstan.com/articles/2052
  if (v >= ax) // if +, wrap out to low end, on boundary will wrap to zero
    v -= ax;
  else if (v < 0) // if -, wrap to high end
    v += ax;
  return v;
#endif
}

double BoxDimensions::UnwrapPBC(double &v, const double ref, const double ax,
                                const double halfAx) const {
  // If absolute value of X dist btwn pt and ref is > 0.5 * box_axis
  // If ref > 0.5 * box_axis, add box_axis to pt (to wrap out + side)
  // If ref < 0.5 * box_axis, subtract box_axis (to wrap out - side)
  // uses bit hack to avoid branching for conditional
#ifdef NO_BRANCHING_UNWRAP
  bool negate = (ref > halfAx);
  double vDiff = v + (ax ^ -negate) + negate;
  return (std::fabs(ref - v) > halfAx) ? v : vDiff;
#else
  if (std::fabs(ref - v) > halfAx) {
    // Note: testing shows that it's most efficient to negate if true.
    // Source:
    // http://jacksondunstan.com/articles/2052
    if (ref < halfAx)
      v -= ax;
    else
      v += ax;
  }
  return v;
#endif
}

