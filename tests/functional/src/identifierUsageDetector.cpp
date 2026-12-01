/*
 * CoDiPack, a Code Differentiation Package
 *
 * Copyright (C) 2015-2026 Chair for Scientific Computing (SciComp), RPTU University Kaiserslautern-Landau
 * Homepage: http://scicomp.rptu.de
 * Contact:  Prof. Nicolas R. Gauger (codi@scicomp.uni-kl.de)
 *
 * Lead developers: Max Sagebaum, Johannes Blühdorn (SciComp, RPTU University Kaiserslautern-Landau)
 *
 * This file is part of CoDiPack (http://scicomp.rptu.de/software/codi).
 *
 * CoDiPack is free software: you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * CoDiPack is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty
 * of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 *
 * See the GNU General Public License for more details.
 * You should have received a copy of the GNU
 * General Public License along with CoDiPack.
 * If not, see <http://www.gnu.org/licenses/>.
 *
 * For other licensing options please contact us.
 *
 * Authors:
 *  - SciComp, RPTU University Kaiserslautern-Landau:
 *    - Max Sagebaum
 *    - Johannes Blühdorn
 *    - Former members:
 *      - Tim Albring
 */
#include <codi.hpp>

#include "../../../include/codi/tools/identifierCacheOptimizer.hpp"

#include "../include/tapeReadWriteBase.hpp"
#include "../include/inputLowLevelFunction.hpp"
#include "../include/multLowLevelFunction.hpp"
#include "../include/outputLowLevelFunction.hpp"

bool constexpr isCacheOptimization = true;

template<typename T_Real>
struct Test {
  using Real = CODI_DD(T_Real, codi::RealReverseIndex);
  using Id = typename Real::Identifier;

  void runTest(std::ofstream& out, std::string const& name) {
    out << "Running: " << name << std::endl;
    using Tape = typename Real::Tape;


    std::vector<Id> inIds(0);

    Real x = 1.0;
    Real y = 2.0;
    Real z = 3.0;

    Tape& tape = Real::getTape();
    tape.setActive();

    tape.registerInput(x);
    tape.registerInput(y);
    tape.registerInput(z);

    inIds.push_back(x.getIdentifier());
    inIds.push_back(y.getIdentifier());
    inIds.push_back(z.getIdentifier());

    Real t = x * x; // Rhs use of x.
    y = t * 5;      // Lhs use of y.
    // z is not used.

    tape.setPassive();

    codi::IdentifierUsageDetector<Tape> iu(inIds, true, true, tape);
    iu.eval();

    out << "x is only used rhs id: " << (iu.rhsUsedIds.size() == 1 && contains(iu.rhsUsedIds, x.getIdentifier())) << std::endl;
    out << "y and z are unused rhs ids: " << (iu.rhsUnusedIds.size() == 2 && contains(iu.rhsUnusedIds, y.getIdentifier()) && contains(iu.rhsUnusedIds, z.getIdentifier())) << std::endl;

    out << "y is only used lhs id: " << (iu.lhsUsedIds.size() == 1 && contains(iu.lhsUsedIds, y.getIdentifier())) << std::endl;
    out << "x and z are unused lhs ids: " << (iu.lhsUnusedIds.size() == 2 && contains(iu.lhsUnusedIds, x.getIdentifier()) && contains(iu.lhsUnusedIds, z.getIdentifier())) << std::endl;
  }

  template<typename L>
  bool contains(L const& list, Id const& id) {
    return list.find(id) != list.end();
  }

  void runAllTests(std::ofstream& out) {
    runTest(out, "testBasic");
  }
};

int main(int nargs, char** args) {
  std::ofstream out("run.out");

  out << "RealReverseIndex:" << std::endl;
  Test<codi::RealReverseIndex> t1;
  t1.runAllTests(out);

  out << "RealReversePrimalIndex:" << std::endl;
  Test<codi::RealReverseIndex> t2;
  t2.runAllTests(out);

  return 0;
}
