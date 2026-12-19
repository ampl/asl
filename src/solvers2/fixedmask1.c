/* Contributed by Sergei Bochkanov, 2026. */
/* Dependency list of the fixed-variable mask for fg_read (fixedmask.c
 * has the pfgh one and the rest of the mask). The fg reader keeps one
 * stream of scalar instructions, which compute the values and the
 * first partials together; w offsets are in units of real.
 *
 * mask_fwd1 records a pair (result, operand) for every operand of
 * every instruction from o up to, not including, end (an exclusive
 * end, unlike mask_fwd, whose oend is the last instruction walked),
 * and at nOPRET one from the returned slot to dst, when dst >= 0.
 * Both branches of an if and all operands of min, max and the list
 * operators are recorded, whatever the numbers choose.
 *
 * Unlike the pfgh walk, this one cannot tell which operands carry a
 * derivative: it follows every instruction, including those whose
 * derivative is zero (floor, ceil, round, trunc, comparisons, counts),
 * so a slot that depends on a free variable only through them is
 * active here and may be inactive for pfgh (section 2.9). That is
 * conservative: it can only leave a singularity reported. */
#include "nlp.h"
#include "opno.hd"
#include "fixedmask.h"

 static void
mask_fwd1(EvalWorkspace *ew, FixedMask *m, int *o, int *end, int dst)
{
	int i, n, **pop;
	plterm *pl;

	while(o && o != end) {
		switch(*o) {
		case nOPRET:
			if (dst >= 0)
				mask_edge_ASL(m, dst, o[1]);
			return;
		case OPGOTO:
		case OPNEXTBLK:
			o = *(int**)(o+1);
			continue;
#ifdef X64_bit_pointers
		case OPGOTOalign:
		case OPNEXTBLKalign:
			o = *(int**)(o+2);
			continue;
		case OPIFnl0align:
		case OPIFnl1align:
		case OPIMPELSE_align:
		case OPMINLIST1align:
		case OPMAXLIST1align:
		case OPLESSalign:
		case OPANDalign:
		case OPORalign:
		case OPPLTERM0align:
		case OPPLTERM1align:
			++o;
			continue;
		case OPCPOWalign:
		case OPCsignpowalign:
			mask_edge_ASL(m, o[6], o[1]);
			o += 7;
			continue;
#endif
		case nOPCPOW:
		case nOPCsignpow:
			mask_edge_ASL(m, o[6], o[5]);
			o += 7;
			continue;
		case nOPIFnl0:
		case nOPIFnl1:
		case nOPIMPELSE:
			/* The reader records the two ranges and their result
			 * slots for fg_write. Skip the copies and join both. */
			pop = (int**)(o + (*o == nOPIFnl1 ? 6 : 5));
			mask_fwd1(ew, m, pop[0], pop[2], -1);
			mask_fwd1(ew, m, pop[1], pop[3], -1);
			mask_edge_ASL(m, o[1], o[3]);
			mask_edge_ASL(m, o[1], o[4]);
			o = pop[4];
			continue;
		case nOPOR:
		case nOPAND:
			/* Visit the short-circuit operand and its final copy. */
			mask_edge_ASL(m, o[1], o[2]);
			o = (int*)((int**)(o+3) + 1);
			continue;
		case nOPMINLIST1:
		case nOPMAXLIST1:
		case nOPMINLIST0:
		case nOPMAXLIST0:
		case nOPSUMLIST:
		case nOPCOUNT:
		case nOPNUMBEROF:
		case nOPNUMBEROFs:
		case nOPANDLIST:
		case nOPORLIST:
		case nOPALLDIFF:
		case nOPSOMESAME:
			n = o[2];
			for(i = 0; i < n; ++i)
				mask_edge_ASL(m, o[1], o[3+i]);
			if (*o == nOPMINLIST1 || *o == nOPMAXLIST1)
				o = (int*)((derpblock**)(o+3+n) + n);
			else
				o += 3+n;
			continue;
		case OPFUNCALL0:
		case OPFUNCALL1:
			n = ew->al[o[2]].n;
			for(i = 0; i < n; ++i)
				mask_edge_ASL(m, o[1], o[3+i]);
			o += 3+n;
			continue;
		case nOPHOL:
			mask_edge_ASL(m, o[1], -1);
			o += o[2];
			continue;
		case nOPPLTERM0:
		case nOPPLTERM1:
			mask_edge_ASL(m, o[1], o[2]);
			pl = (plterm*)(o+3);
			o = (int*)&pl->bs[2*pl->n-1];
			continue;
		case nOPPLUS: case nOPMINUS: case nOPMULT:
		case nOPDIV0: case nOPDIV1: case nOPDIV2: case nOPDIV3:
		case nOPREM0: case nOPREM1:
		case nOPPOW0: case nOPPOW1: case nOPPOW2: case nOPPOW3: case nOPPOW4:
		case nOPsignpow0: case nOPsignpow1: case nOPsignpow2:
		case nOPsignpow3: case nOPsignpow4:
		case nOP_atan20: case nOP_atan21: case nOP_atan22: case nOP_atan23:
		case nOPLESS0: case nOPLESS1:
		case nOPLT: case nOPLE: case nOPEQ: case nOPGE: case nOPGT: case nOPNE:
		case nOPATLEAST: case nOPATMOST: case nOPEXACTLY:
		case nOPNOTATLEAST: case nOPNOTATMOST: case nOPNOTEXACTLY:
		case nOP_IFF: case nOPintDIV: case nOPprecision: case nOPround: case nOPtrunc:
			mask_edge_ASL(m, o[1], o[2]);
			mask_edge_ASL(m, o[1], o[3]);
			if (*o == nOPLESS1)
				o = (int*)((derpblock**)(o+4) + 2);
			else
				o += 4;
			continue;
		case nFLOOR: case nCEIL: case nOPABS0: case nOPABS1:
		case nOPUMINUS: case nOPNOT: case OPCOPY: case OPCOPYSYM:
		case OP2POW0: case OP2POW1: case OP2signpow0: case OP2signpow1:
		case nOP_tanh0: case nOP_tanh1: case nOP_tan0: case nOP_tan1:
		case nOP_sqrt0: case nOP_sqrt1: case nOP_sinh0: case nOP_sinh1:
		case nOP_sin0: case nOP_sin1: case nOP_log100: case nOP_log101:
		case nOP_log0: case nOP_log1: case nOP_exp:
		case nOP_cosh0: case nOP_cosh1: case nOP_cos0: case nOP_cos1:
		case nOP_atanh0: case nOP_atanh1: case nOP_atan0: case nOP_atan1:
		case nOP_asinh0: case nOP_asinh1: case nOP_asin0: case nOP_asin1:
		case nOP_acosh0: case nOP_acosh1: case nOP_acos0: case nOP_acos1:
		case nOP_logistic0: case nOP_logistic1:
			mask_edge_ASL(m, o[1], o[2]);
			o += 3;
			continue;
		default:
			/* An internal error: a reader emitted an instruction this
			 * walk does not know. exit is mainexit_ASL (asl.h). */
			fprintf(Stderr, "\nUnexpected opno %d in mask_fwd1()\n", *o);
			fflush(Stderr);
			exit(1);
			}
		}
	}

/* Defined variables first, in the order the evaluators compute them
 * (ncom0 shared ones, then ncom1 local ones, numbered from defvar0),
 * each with its linear part; then the objectives and constraints. */
 void
mask_compile1_ASL(EvalWorkspace *ew, FixedMask *m)
{
	ASL_fg *asl = (ASL_fg*)ew->asl;
	int dst, i;
	uint j;
	linpart *lp;

	dst = asl->i.defvar0;
	for(i = 0; i < ncom0; ++i, ++dst) {
		mask_fwd1(ew, m, cexps[i].o.e, 0, dst);
		if ((lp = cexps[i].lp))
			for(j = 0; j < lp->n; ++j)
				mask_edge_ASL(m, dst, lp->lc[j].varno);
		}
	for(i = 0; i < ncom1; ++i, ++dst) {
		mask_fwd1(ew, m, cexps1[i].o.e, 0, dst);
		if ((lp = cexps1[i].lp))
			for(j = 0; j < lp->n; ++j)
				mask_edge_ASL(m, dst, lp->lc[j].varno);
		}
	for(i = 0; i < asl->i.nlo0; ++i)
		mask_fwd1(ew, m, obj_de[i].o.e, 0, -1);
	for(i = 0; i < asl->i.nlc0; ++i)
		mask_fwd1(ew, m, con_de[i].o.e, 0, -1);
	}
