// This file is part of the Peano project. For conditions of distribution and
// use, please see the copyright notice at www.peano-framework.org
#pragma once

/**
 * @file
 *
 * Curvature terms which several CCZ4 kernels share
 *
 * The conformal Ricci tensor enters the CCZ4 equations and, once the scalar
 * field of the scalar-tensor theory is a solver of its own, the equation of
 * its K_Phi as well. The routines below hold each formula once, and all
 * kernels call them.
 *
 * Unlike the convention that headers only declare, the routines are
 * implemented here and forced inline, so a kernel which calls them performs
 * the same operations as one which spells them out. Without the attribute,
 * clang calls riccihatNonConservativePart() out of line, and the
 * non-conservative products become 10 to 15 % slower (Apple clang 14, arm64).
 * Unlike tarch's InlineMethod, the attribute does not depend on
 * UseManualInlining. It precedes the declaration, where GCC accepts it, too
 * (src/exagrype/ccz4/adrs/0009-the-kernels-do-few-operations.md).
 *
 * The kernels evolve phi itself, with the non-logarithmic gradients
 * P_i = d_i phi and A_i = d_i alpha
 * (src/exagrype/ccz4/adrs/0008-the-kernels-evolve-phi.md).
 */

namespace exagrype {
  namespace ccz4 {
    /**
     * Contraction g^ij M_ij of a symmetric matrix with the inverse conformal
     * metric
     *
     * @param g_contr Inverse conformal metric.
     * @param M       Symmetric matrix. Only the upper triangle is read.
     */
    __attribute__((always_inline)) inline double traceOfSymmetricMatrix(
      const double g_contr[3][3],
      const double M[3][3]
    ) {
      return g_contr[0][0] * M[0][0]
           + g_contr[1][1] * M[1][1]
           + g_contr[2][2] * M[2][2]
           + 2.0 * ( g_contr[0][1] * M[0][1]
                   + g_contr[0][2] * M[0][2]
                   + g_contr[1][2] * M[1][2] );
    }

    /**
     * Part of Riccihat, the conformal Ricci tensor with the Z4 terms, which
     * is linear in the derivatives of the evolved quantities
     *
     * This is the share of the non-conservative product. Riccihat replaces
     * the contracted Christoffel symbols by Ghat, so its derivative brings in
     * the Z4 terms. The scalar-tensor theory scales these by 1/F: it hands in
     * another field instead of the derivative of Ghat.
     *
     * @param g_cov    Conformal metric.
     * @param g_contr  Inverse conformal metric.
     * @param dGhat    dGhat[k][i] is the derivative of Ghat^i along k.
     * @param dDD      dDD[k][l][i][j] is the derivative of D_lij along k.
     * @param dPP      dPP[k][i] is the derivative of P_i along k.
     * @param invPhi   1/phi.
     * @param Riccihat Result, a symmetric matrix.
     */
    __attribute__((always_inline)) inline void riccihatNonConservativePart(
      const double g_cov[3][3],
      const double g_contr[3][3],
      const double dGhat[3][3],
      const double dDD[3][3][3][3],
      const double dPP[3][3],
      const double invPhi,
      double       Riccihat[3][3]
    ) {
      const double trdPP = g_contr[0][0] * dPP[0][0]
                         + g_contr[1][1] * dPP[1][1]
                         + g_contr[2][2] * dPP[2][2]
                         + g_contr[0][1] * (dPP[0][1] + dPP[1][0])
                         + g_contr[0][2] * (dPP[0][2] + dPP[2][0])
                         + g_contr[1][2] * (dPP[1][2] + dPP[2][1]);
      for (int i = 0; i < 3; i++)
      for (int j = i; j < 3; j++) {
        const double temp1
          = g_cov[0][i] * dGhat[j][0] + g_cov[0][j] * dGhat[i][0]
          + g_cov[1][i] * dGhat[j][1] + g_cov[1][j] * dGhat[i][1]
          + g_cov[2][i] * dGhat[j][2] + g_cov[2][j] * dGhat[i][2];
        const double temp2
          = g_contr[0][0] * dDD[0][0][i][j]
          + g_contr[1][1] * dDD[1][1][i][j]
          + g_contr[2][2] * dDD[2][2][i][j]
          + g_contr[0][1] * (dDD[0][1][i][j] + dDD[1][0][i][j])
          + g_contr[0][2] * (dDD[0][2][i][j] + dDD[2][0][i][j])
          + g_contr[1][2] * (dDD[1][2][i][j] + dDD[2][1][i][j]);
        Riccihat[i][j] = 0.5 * invPhi * (dPP[i][j] + dPP[j][i])
                       + 0.5 * temp1 - temp2
                       + invPhi * g_cov[i][j] * trdPP;
        Riccihat[j][i] = Riccihat[i][j];
      }
    }
  } // namespace ccz4
} // namespace exagrype
