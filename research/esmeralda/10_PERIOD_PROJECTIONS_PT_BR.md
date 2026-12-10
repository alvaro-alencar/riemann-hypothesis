# Etapa 10 — Normalização de Schur e obstrução à curvatura de determinantes

10/12/2026. Continuação da Etapa 09, commit 92bdf13089bc63c3cfe6eb1ab7885307a7e9e61c. Resultado em texto no modelo complexo de classes livres e avaliações coerentes. Não é prova de Legendre, nem certificação formal dos operadores de Alpöge. Nenhuma reivindicação de originalidade das ferramentas clássicas.

## 1. Fixação do modelo e da medida

Fixe D como nas Etapas 07–09, com x=(n+1)^2, A=#aPlaces>0, B=#bPlaces>0, k=D.k, m=D.m, b=D.b. O nível J de origem, os grupos, a projeção ao Levi e o espaço-alvo Y são fixos enquanto a ordem longa L varia. A representação complexa de origem é V_L=tensor_{tau em aPlaces} Sym^L(C^k); sua dimensão é d_L=binom(L+k-1,k-1)^A. Usamos o produto interno tensorial da Etapa 09. Não se identifica automaticamente essa norma com a normalização integral de Weyl do upstream.

Seja H_fin o grupo finito gerado pelos scalings centrais modulo J (Etapa 09); seja O o conjunto de órbitas da ação livre de H_fin nas classes finitas. Para um caráter chi de H_fin, S_{L,chi} ~= direct_sum_{o em O} V_L, pela extensão de valores em representantes. Damos a S a norma da soma direta SEM dividir por #O. Escolha um covetor coerente unitário em cada lugar ativo, com a mesma direção para todos os graus.

Referências upstream fixadas em 0799eb736d828bc0009fa33d0c82c3e8db1fd56b:

- [ShortColumns.lean:267–313](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L267-L313) usa extensão por delta forms em classes livres.
- [ShortColumns.lean:403–415](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L403-L415) e [743–782](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L743-L782) dão o argumento de classes livres nos níveis relevantes.
- [Equivariant.lean:249–268](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/Lib/Weil/Periods/Equivariant.lean#L249-L268): sourceFn = psi_U vezes o coeficiente algFormCoeff no Levi.
- [BesselIntegral.lean:516–554](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/Lib/Weil/Periods/BesselIntegral.lean#L516-L554): integral_besselMeasure_eq_of_mean dá a passagem ao Levi para funções que satisfazem as hipóteses. Para funções que dependem apenas do Levi, a média é a própria função. O fator comum da medida desaparece ao normalizar ambas as medidas de quociente à massa 1.
- [PoincareMap.lean:146–170](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/PoincareMap.lean#L146-L170): definição e identidade do período. A medida original pode ter outra normalização; nesta etapa usamos a medida de probabilidade, para o D fixo.

No Levi definido, a parte arquimediana é um produto de U(k). Como o nível finito é livre, o quociente pelo nível é uma união finita de cópias desse grupo compacto, uma por classe, sem estabilizadores racionais. As massas das classes são iguais, por Haar: cada cópia vem de uma mesma célula K_infinito x J, transladada por um representante, e a ação racional não identifica pontos dentro da célula. A probabilidade em cada classe é 1/(#O |H_fin|). Nas coordenadas de uma órbita, a avaliação de f em um representante de classe z é chi(z) vezes a avaliação coerente do valor f_o; o transporte racional no grupo definido é unitário. Esta é uma dedução no modelo complexo com as hipóteses de liberdade da Etapa 09, não uma nova prova Lean de desintegração.

## 2. Lema: avaliação escalada e projeções ortogonais

Seja R o quociente de Bessel, com sua medida de probabilidade mu, e A_{L,chi}:S_{L,chi}->L²(R,mu) o mapa f -> W_f. Esta notação A_{L,chi} não é a cardinalidade A. Por sourceFn_mul, W_f(r)=psi_U(u) ell_{L,h}(f) quando r=u h. O produto W_f conjugado(W_g) elimina o caráter unipotente, logo depende somente do Levi. A identidade de medida acima permite calcular a norma e os produtos internos nele.

Para uma representação irreducível unitária rho de dimensão d de grupo compacto e covetor unitário t, Schur dá

    integral <rho(h)v,t> conj(<rho(h)w,t>) dh = <v,w>/d.

Prova: a média de conjugados do projetor de posto um associado a t comuta com rho, portanto é escalar, e o traço é 1. A representação V_L é irreducível para o produto de U(k), já que cada potência simétrica é irreducível; o dual também o é. A ortogonalidade entre L distintos também segue imediatamente por integração de um escalar central e^{i theta} em um lugar ativo, cujo expoente é L-L' (com eventual sinal comum da convenção dual). Para chi distintos a ortogonalidade vem da soma dos caracteres em H_fin.

Usando as massas das classes e a norma de soma direta, resulta exatamente

    A_{L,chi}* A_{L,chi} = (1/(#O d_L)) I,
    A_{L,chi}* A_{L',chi'} = 0 se (L,chi)!=(L',chi').

A segunda igualdade é um mapa entre origens distintas. Todas as origens são não nulas neste modelo. Defina I_{L,chi}=sqrt(#O d_L) A_{L,chi}. É uma isometria para o espaço de funções. Logo

    Pi_{L,chi}=I_{L,chi} I_{L,chi}*
    Pi*=Pi, Pi²=Pi, ||Pi||_op=1.

Os projetores associados a pares distintos são ortogonais. A soma de qualquer família finita é um projetor, portanto <=I. O núcleo não normalizado A A* é o núcleo coerente da Etapa 09 (com a fase unipotente ou sem ela no modelo neutro); normalizá-lo multiplica por #O d_L. Para a versão neutra a demonstração de ortogonalidade é a mesma. A diagonal do núcleo não normalizado é 1; a diagonal normalizada é #O d_L. O traço é igual ao posto #O d_L e a norma Hilbert–Schmidt ao quadrado de A A* é 1/(#O d_L).

Portanto a concentração angular do núcleo não dá decaimento em norma de operador APÓS a normalização: é exatamente um projetor. Isso não exclui decaimento de uma projeção aplicada a uma função específica.

Referência de teoria de representações: Schur orthogonality, https://openmaths.org/courses/representations-of-compact-groups/reader/courses/representations-of-compact-groups/matrix-coefficients-and-the-peter-weyl-theorem.html . São identidades clássicas.

## 3. Uma cota conjunta real para os períodos complexos

Fixe o ponto arquimediano g e o espaço-alvo comum Y com a norma de Petersson. Defina E:Y->L²(R,mu), E y(r)=y(rg). O quociente é compacto e as funções são contínuas; em dimensão finita E é limitado. Não supomos uma cota uniforme para ||E|| à medida que D varia. Usando a medida de probabilidade e os funcionais coerentes escolhidos, o período definido em texto pela identidade de Riesz é P_{L,chi}=E* A_{L,chi}, a menos das convenções conjugadas equivalentes.

Para cada par, ponha

    Q_{L,chi}=#O d_L P_{L,chi} P_{L,chi}*
             = E* Pi_{L,chi} E.

Assim Q>=0 e, para qualquer conjunto FINITO F de pares,

    sum_{(L,chi) em F} Q_{L,chi} <= E*E

em ordem de operadores positivos. Também vale para a soma monotônica no limite em dimensão finita; em particular a soma dos traços é <= tr(E*E). Para D fixo, os traços de Q_{L,chi} tendem a zero quando L tende ao infinito, por somabilidade. Esta última afirmação não pode ser usada na escala variável n da pesquisa sem uniformidade sobre D e E.

A identidade é genuína para os períodos COMPLEXOS parametrizados com alvo comum e norma escolhida. Não se deduz que sejam a família de Poincare normalizados do upstream: seus funcionais de Bessel e fatores de seesaw podem depender do peso, e a construção integral não foi estendida.

## 4. Contramodelo de determinantes

Mesmo a informação conjunta acima, junto à positividade estrita de cada Q_i, não implica cota uniforme da segunda diferença dos log-determinantes.

Considere três projetores ortogonais sobre os três blocos de C^r direct_sum C^r direct_sum C^r, e E:Y=C^r->C^(3r) dado por

    E v = (sqrt(a_-)v, sqrt(a_0)v, sqrt(a_+)v),

com a_i>0 e soma a_i<=1. Então Q_i=a_i I_r, E*E<=I_r, e

    Delta² log det Q = r log(a_- a_+/a_0²).

Escolhendo (1/4,epsilon,1/4), com epsilon positivo tendendo a zero, a curvatura vai a +infinito. Escolhendo (epsilon,1/4,epsilon), vai a -infinito. As duas famílias satisfazem as mesmas hipóteses estruturais de projeções ortogonais, energia limitada e invertibilidade. O exemplo pode ser realizado dentro de quaisquer três imagens ortogonais de dimensão ao menos r por isometrias dos blocos. Não se afirma que esses E sejam avaliações de formas automórficas de Alpöge.

Conclusão lógica: normalização e ortogonalidade, mesmo juntas, não fornecem a comparação de três graus que precisamos. Não é uma impossibilidade de usar informações aritméticas mais fortes da construção, nem uma refutação de RH ou Legendre.

## 5. A curvatura explícita da dimensão também não produz a margem

A normalização entre P P* e Q tem fator #O d_L. Como #O é fixo em D, a contribuição à segunda diferença do logaritmo do determinante por dimensão do alvo é a curvatura de log d_L (se os determinantes forem não nulos).

Para L>t>0 inteiros,

    Delta² log d_L = A sum_{i=1}^{k-1} log(1-t²/(L+i)²) <=0,

pela fórmula produto do coeficiente binomial. Usando -log(1-v)<=v/(1-v) para 0<=v<1,

    |Delta² log d_L| <= A (k-1)t²/((L+1)²-t²).

Na Etapa 08, L=b z0, t=b h, z0=(n²+(n+1)²)/2, h=n+1/2. Assim t²/((L+1)²-t²)=O(1/x), com x=(n+1)². Como k=O(x^5), A/B<=log b e m>=sqrt x,

    |Delta² log d_L|/(m b B) = O(x^4 log b/(m b)) = o(1).

Isso usa b>=x1^100 e x1>=x^1000. A cota é uniforme em D admissíveis e não exige RH. Trata-se da contribuição escalar da dimensão por dimensão do alvo, não da curvatura de uma norma Weyl integral. Em particular, este fator não gera a margem constante eta/phi(q) procurada na Etapa 08 na escala m b B.

## 6. Decisão científica: suspender esta linha restrita

Etapas 07–10 estabeleceram a localização aritmética em D fixo, a remoção da contribuição distante sob GRH, a preservação do peso do alvo, a identidade fatorial, a multiplicação graduada e a projeção ortogonal dos períodos complexos. Nenhuma delas, nem sua combinação aqui, produziu a desigualdade de curvatura requerida na Etapa 08. A construção aritmética simultânea das redes e dos fatores de seesaw permanece não demonstrada.

Não investir em novas reformulações do mesmo proxy sem uma hipótese quantitativa não tautológica. Suspender a tentativa de obter a curvatura de determinantes exclusivamente por multiplicação coerente e normalização complexa. Uma retomada exigiria uma proposição aritmética específica de compatibilidade dos fatores e índices p-ádicos para três ordens, com erro o(m b B), ou uma estimativa efetiva das projeções E*Pi E que utilize propriedades particulares de E. Nenhum desses mecanismos foi provado nesta etapa.

A próxima linha sugerida é confrontar a cota de segundo momento da Etapa 05 com o critério de Selberg em intervalos localizados de Bazzanella, Prime numbers between squares (2004), https://iris.polito.it/handle/11583/2496963 . A literatura já possui provas condicionais mediante informação adicional sobre essa integral; não atribuir isso a RH isoladamente. Examinar a uniformidade e a escala do erro do critério antes de propor nova desigualdade. Separadamente, a auditoria dos cinco enunciados originais e a execução independente de Lean/Comparator continuam objetivos válidos, distintos da prova de Legendre.

## 7. Testes reais e status

    python research/esmeralda/period_projection_test.py

Executado localmente: 6/6 testes aprovados em 0.019 s, Python com NumPy. Testes de integrais polinomiais da esfera e razão de dimensões em aritmética racional exata; ortogonalidade discreta, projeções, compressões positivas e contramodelo matricial em ponto flutuante. O teste de esfera usa a distribuição Dirichlet(1,...,1) das coordenadas quadráticas e integração das fases, não integração dos períodos automórficos reais. Hash Git do código executado: 926dda5cdb3449dbab146dc6c274f0d6fe6764e5.

Nenhuma formalização Lean nova, nenhum certificado p-ádico ou de seesaw, nenhum PR upstream. Originalidade científica não estabelecida. A main e a demonstração upstream permanecem intactas; não houve gasto. A conclusão negativa é sobre a suficiência de hipóteses abstratas, e não sobre a conjectura de Legendre.
