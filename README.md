<p align="center">
  <img src="images/Cabecalho.png" alt="Cabeçalho" width="100%">
</p>

# Comandos para Extração e Análise de Resultados no GROMACS

**Autor:** Abraham Contreras

> **Guia Rápido de Pós-Processamento e Análises de Dinâmica Molecular (MD)**

---

## 1. Tratamento da Trajetória (PBC, Centralização e Alinhamento)

### O que são Condições de Contorno Periódicas (PBC)?

Condições de Contorno Periódicas (*Periodic Boundary Conditions* - PBC) previnem efeitos de borda simulando um sistema infinito.

Com o movimento difusivo durante a simulação, é comum observar:

* Proteínas "quebradas" cruzando a borda da caixa.
* Moléculas saindo do centro ou buracos visíveis no solvente.
* Mudar a forma aparente da caixa (ex: dodecaedro para cubo inclinado).

---

### Fluxo Completo de Tratamento da Trajetória

Para realizar análises estruturais corretas, a trajetória deve passar por **três etapas de tratamento**:

#### Etapa 1: Remover quebras da molécula (`-pbc mol` ou `-pbc res`)

```bash
gmx trjconv -s md.tpr -f md.xtc -o md_noPBC.xtc -pbc mol -ur compact

```

* **Seleção:** `System` (0)
* *Nota:* Caso tenha múltiplos monômeros ou complexos que se separam, pode ser necessário testar `-pbc nojump` ou `-pbc cluster`.

#### Etapa 2: Centralizar o soluto na caixa (`-center`)

```bash
gmx trjconv -s md.tpr -f md_noPBC.xtc -o md_centered.xtc -center -pbc mol -ur compact

```

* **Seleção de Centralização:** `Protein` (1)
* **Seleção de Saída:** `System` (0)

#### Etapa 3: Alinhamento Rotacional e Traslacional (`fit rot+trans`) — *Etapa Crítica*

> **Por que o Fit é indispensável?** > Sem o alinhamento de superposição, a rotação global da proteína durante a simulação será contabilizada como desvio estrutural, **distorcendo completamente os cálculos de RMSD e RMSF**.

```bash
gmx trjconv -s md.tpr -f md_centered.xtc -o md_fit.xtc -fit rot+trans

```

* **Seleção para Ajuste (Fit):** `Backbone` (4)
* **Seleção de Saída:** `System` (0)

---

## 2. Análises Estruturais Básicas

Utilize a trajetória tratada (`md_fit.xtc`) para realizar as análises abaixo:

### Root-Mean-Square Deviation (RMSD)

Mede o desvio estrutural médio em relação a uma estrutura de referência ao longo do tempo. O alcance de um platô indica equilíbrio do sistema.

```bash
gmx rms -s md.tpr -f md_fit.xtc -o rmsd.xvg -tu ns

```

* **Seleção de Ajuste:** `Backbone` (4)
* **Seleção de Cálculo:** `Backbone` (4)

---

### Raio de Giro ($R_g$)

Avalia a compactação da estrutura. Um aumento no raio de giro indica desestruturação ou desnovelamento da proteína.

```bash
gmx gyrate -s md.tpr -f md_fit.xtc -o gyrate.xvg

```

* **Seleção:** `Protein` (1)

---

### Root-Mean-Square Fluctuation (RMSF)

Mede a mobilidade de cada resíduo individual ao longo do tempo. Revela regiões flexíveis (alças/loops) e rígidas (estruturas secundárias).

```bash
gmx rmsf -s md.tpr -f md_fit.xtc -o rmsf.xvg -res

```

* **Seleção:** `Backbone` (4)

#### Gerar PDB com valores de RMSF no B-Factor (Visualização 3D)

Mapeia os valores de flutuação no arquivo PDB para colorir regiões flexíveis em programas como VMD ou Chimera.

```bash
gmx rmsf -s md.tpr -f md_fit.xtc -oq rmsf_bfactor.pdb -res

```

* **Seleção:** `Protein` (1)

---

## 3. Análises Interativas e de Superfície

### Área de Superfície Acessível ao Solvente (SASA)

Calcula a área exposta ao solvente usando o algoritmo de Eisenhaber et al.

```bash
gmx sasa -f md_fit.xtc -s md.tpr -n index.ndx -o sasa.xvg -or sasa_perresidue.xvg -tu ns -pbc yes

```

---

### Ligações de Hidrogênio (H-Bonds)

Calcula o número de ligações de hidrogênio internas ou entre grupos de seleção com base em critérios de distância e ângulo.

```bash
gmx hbond -f md_fit.xtc -s md.tpr -tu ns

```

---

### Distância Mútua entre Grupos

Mede a distância mínima ou entre centros de massa de dois grupos selecionados.

```bash
gmx pairdist -f md_fit.xtc -s md.tpr -o pairdist.xvg -tu ns

```

---

### Estrutura Secundária (DSSP)

Mapeia a transição de estruturas secundárias ($\alpha$-hélices, folhas-$\beta$) ao longo da trajetória.

```bash
# Executar a análise DSSP
gmx dssp -f md_fit.xtc -s md.tpr -o dssp.xpm -sc scount.xvg -tu ns

# Converter XPM para formato vetorial PostScript (EPS)
gmx xpm2ps -f dssp.xpm -o dssp.eps -di in.m2p

```

---

## 4. Manipulação de Arquivos e Utilidades

### Gerar Grupos Customizados no Index (`make_ndx`)

Útil para selecionar resíduos, cadeias ou átomos específicos para análises direcionadas.

```bash
gmx make_ndx -f md.tpr -o index.ndx

```

> **Exemplo de Sintaxe Interna:** > `r 59-171 & 4` (Seleciona o backbone dos resíduos 59 a 171)

---

### Agrupamento Estrutural (Clusterização)

Agrupa conformações semelhantes da trajetória com base em uma matriz de RMSD.

```bash
gmx cluster -f md_fit.xtc -s md.tpr -cutoff 0.1 -dist -sz -ntr -clid -wcl 0 -method gromos

```

* **Seleção para cálculo de RMSD:** `Backbone` (4)
* **Seleção para estrutura de saída:** `Protein` (1)

---

## 5. Gerenciamento de Simulações

| Ação | Comando |
| --- | --- |
| **Estender o tempo de simulação** (+50 ns) | `gmx convert-tpr -s md.tpr -extend 50000 -o md_ext.tpr` |
| **Continuar dinâmica interrompida** | `gmx mdrun -s md.tpr -cpi md.cpt -v -deffnm md` |
| **Continuar extensão (novos arquivos)** | `gmx mdrun -s md_ext.tpr -cpi md.cpt -noappend -v -deffnm md_ext` |
| **Continuar extensão (sobrescrever/anexar)** | `gmx mdrun -s md_ext.tpr -cpi md.cpt -v -append -deffnm md` |
| **Concatenar trajetórias (`.xtc`)** | `gmx trjcat -f md_1.xtc md_2.xtc -o trajectory_full.xtc` |

---

## 6. Automação: Conversão de Arquivos `.xvg` para Dados Brutos (`.txt`)

Comandos em linha única para limpar o cabeçalho do GROMACS e deixar os dados prontos para **Python**, **R** ou **GraphPad**:

```bash
# Raio de Giro
awk '!/^[#@]/ {print $1, $2}' gyrate.xvg > gyrate.txt

# RMSD
awk '!/^[#@]/ {print $1, $2}' rmsd.xvg > rmsd.txt

# RMSF
awk '!/^[#@]/ {print $1, $2}' rmsf.xvg > rmsf.txt

# SASA
awk '!/^[#@]/ {print $1, $2}' sasa.xvg > sasa.txt

# H-Bonds
awk '!/^[#@]/ {print $1, $2, $3}' hbnum.xvg > hbnum.txt

```
<p align="center">
  <img src="images/footer.png" alt="Rodapé" width="100%">
</p>
