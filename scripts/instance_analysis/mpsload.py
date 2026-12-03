import highspy, numpy as np, scipy.sparse as sp
def load(path):
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.readModel(path)
    lp=h.getLp(); A=lp.a_matrix_
    n,m=lp.num_col_,lp.num_row_
    M=sp.csc_matrix((np.array(A.value_),np.array(A.index_),np.array(A.start_)),shape=(m,n)).tocsr()
    integ=np.array(lp.integrality_) if len(lp.integrality_) else np.zeros(n)
    return dict(A=M,c=np.array(lp.col_cost_),lb=np.array(lp.col_lower_),ub=np.array(lp.col_upper_),
                rl=np.array(lp.row_lower_),ru=np.array(lp.row_upper_),isint=np.array([t==highspy.HighsVarType.kInteger for t in lp.integrality_]) if len(lp.integrality_) else np.zeros(n,bool),sense=lp.sense_,n=n,m=m,h=h)
