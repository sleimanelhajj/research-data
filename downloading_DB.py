from tdc.multi_pred import DTI

# 1. Davis (Kinase inhibitors)
# Downloads and cleans automatically
davis_data = DTI(name = 'DAVIS')
davis_split = davis_data.get_split() 
# Access train/test: davis_split['train'], davis_split['test']

# 2. Kiba (Kinase inhibitors - Integrated BioActivity)
# Downloads and cleans automatically
kiba_data = DTI(name = 'KIBA')
kiba_split = kiba_data.get_split()

# 3. BindingDB (Massive database)
# You can choose specific metrics like Kd, Ki, or IC50.
# 'BindingDB_Kd' is the standard for Drug-Target Interaction (DTI)
bindingdb_data = DTI(name = 'BindingDB_Kd')
bindingdb_split = bindingdb_data.get_split()