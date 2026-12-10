# Etapa 07 — Curvatura aritmética com os dados de Alpöge fixos

10/12/2026. Pesquisa independente; demonstrações em texto, não certificadas em Lean. Retorno ao núcleo aritmético após a obstrução da Etapa 06. Não é prova de Legendre, nem reivindicação de originalidade. Todas as referências a código upstream estão no commit fixado 0799eb736d828bc0009fa33d0c82c3e8db1fd56b.

## 1. Objetos efetivamente existentes

A Etapa 02 mostrou que substituir x1 pelo quadrado adjacente viola x1>=x^1000. Para cada n suficientemente grande, escolha D admissível com x=(n+1)^2 e mantenha D fixo durante três avaliações. Não supomos um único D para todos os n. Fixamos P=(q,d) na passagem assintótica, com q múltiplo positivo de 18480 e d primo congruente a q/2-1 mod q; em particular (q,d)=1 e a torção quadrática mod d não é principal.

Notação: a_D=xb (ordem longa), r=x1/x (não o posto r do código), A=#aPlaces, B=#bPlaces, k0=D.k e m=D.m. As condições upstream dão B>0, B<=A, A/B<=log b e log b<=x^(1/100).

A função s(y,tau)=D.primeSum y tau existe para y real em [AdmissibleData.lean:269–277](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Data/AdmissibleData.lean#L269-L277). Também existe s_p(y,tau)=D.localPrimeSum p y tau em [PrimeMeasures.lean:53–70](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/PrimeMeasures.lean#L53-L70). D.gain p usa somente y=a_D na parcela de aPlaces, não uma família geométrica parametrizada por y.

[Estimates.lean:87–107](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/Estimates.lean#L87-L107) dá s(y,tau)=2 sum_p s_p(y,tau) log p para y<=a_D, com soma finita sobre p<x1; primos split não contribuem.

## 2. Lema algébrico: localização com um único D

Sejam z_-=n², z_+=(n+1)²=x, z0=(z_-+z_+)/2, h=(z_+-z_-)/2=n+1/2. Defina Delta² f=f(z_-)-2f(z0)+f(z_+).

Ponha lambda(l)=Lambda(l)(1-chi_K(l)) e lambda_q(l)=lambda(l) 1_{l=1 mod q}. Defina H(z)=(1/b) sum_{tau in aPlaces} s(bz,tau), para 0<=z<=x. Como b z<=a_D, o suporte finito da prova permanece válido.

O lema [card_filter_mem_bPlaces, PrimeSums.lean:98–118](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/PrimeSums.lean#L98-L118) dá exatamente B pesos b quando l=1 mod q, zero em caso contrário; os demais pesos são b/r=a_D/x1. Aplicando essa contagem a (bz/l-kappa)_+, obtemos

    H(z) = B sum_l lambda_q(l)(z/l-1)_+
         + sum_l (A lambda(l)-B lambda_q(l))(z/l-1/r)_+.

É a extensão algébrica em y do argumento de [PrimeSums.lean:120–143](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/PrimeSums.lean#L120-L143). O código citado prova o caso y=a_D; a extensão segue da mesma contagem de pesos, sem nova certificação Lean.

Para l,c>0,

    Delta²[(z/l-c)_+] = (h-|z0-lc|)_+/l.

Prova: fatorar 1/l e separar lc em relação a z_-,z0,z_+. Fora da janela a segunda diferença é zero; nas duas metades ela é a distância ao extremo mais próximo dividida por l.

Logo Delta² H=B U+V, onde

    U = sum_l lambda_q(l) (h-|l-z0|)_+/l,
    V = sum_l (A lambda(l)-B lambda_q(l)) (h-|l/r-z0|)_+/l.

U está suportada estritamente em (n²,(n+1)²); V em (r n²,r(n+1)²), perto de x1. Ambas são não negativas. Como x1<=a_D, estender as somas a todos os inteiros positivos não adiciona termos.

## 3. A contribuição distante é removível sob GRH

Defina J=integral_{z_-}^{z_+}(h-|s-z0|)/s ds. Por integração por partes nas duas metades,

    J = z_- log z_- - 2 z0 log z0 + z_+ log z_+
      = h²/z0 + O(h^4/z0^3) -> 1.

A integral de W_r(t)=(h-|t/r-z0|)_+/t na janela distante é J por substituição t=rs.

Sob GRH, para q,d fixos, ortogonalidade dos caracteres e fórmula explícita dão

    sum_{l<=t} lambda(l) = t + O_d(sqrt(t) log²(2t)),
    sum_{l<=t} lambda_q(l) = t/phi(q) + O_{q,d}(sqrt(t) log²(2t)).

Nenhum produto de um caráter mod q com a torção quadrática não principal mod d se torna principal, pois (q,d)=1. Termos de ramificação/imprimitividade são absorvidos no erro. Referência: The prime number theorem for primes in arithmetic progressions at large values, Q. J. Math. 74 (2023), Teorema 4.3, https://academic.oup.com/qjmath/article/74/4/1505/7240642 . Não se usa Legendre.

W_r é contínuo, cresce até t=r z0 e decresce depois; sua variação total é 2h/(r z0), pois seu máximo é h/(r z0) e os extremos são zero. A soma parcial de Stieltjes implica

    V = (A-B/phi(q)) J
        + O_{q,d}((A+B) h log²(2x1)/sqrt(x1)).

Com efeito, a janela distante está na escala x1, r z0~x1, e o erro ponderado é majorado pelo supremo do erro acumulado vezes a variação total.

Dividindo por B e usando A/B<=log b<=x^(1/100), h~sqrt x e x1>=x^1000,

    V/B = (A/B-1/phi(q))J + O_{q,d}(x^(-499.49) log²(2x)).

A cota segue da monotonicidade eventual de log²(2t)/sqrt(t). As constantes são implícitas, não certificadas; trata-se de precisão assintótica, não erro numérico provado para valores finitos. Uniformemente sobre D admissíveis com P fixo,

    Delta² H / B - (A/B-1/phi(q)) J = U + o(1).

## 4. Conexão exata com ganhos de divisibilidade

Defina o ganho auxiliar (não nova construção de theta):

    G_p(z)=m [sum_{tau in aPlaces} s_p(bz,tau) + k0 D.localPrimeSumTotal(p)].

G_p(x)=D.gain p; o segundo termo é constante em z. Pela identidade de agrupamento por primos,

    Delta² H / B = (2/(mbB)) sum_{p<x1} Delta² G_p log p.

Ponha e_p(z)=floor(G_p(z)-D.allowedLoss(p)), fixando as perdas da construção. A segunda diferença elimina a perda constante, e |Delta² e_p-Delta² G_p|<2, por floor(v)=v-{v}. Substituir G_p por e_p produz erro absoluto <=4 theta(x1)/(mbB)=o(1), pois b>=x1^100. Se incluirmos o primo de nível N>=x1, sua parcela é constante e cancela. Arredondamento, isoladamente, não é o obstáculo.

Defina L_D=(2/(mbB)) sum Delta² e_p log p. Sob GRH,

    L_D - (A/B-1/phi(q)) J = U + o(1).

Sem primo no intervalo, U recebe somente potências próprias. Pelo lema das Etapas 01–03, a massa sem peso dessas potências é <=B_n=log(z_+) sum_{3<=k<=floor(log_2(z_+-1))} 1/k. Como lambda_q<=2 Lambda e o peso local é <=h/z_-, temos U<=2(h/z_-)B_n=O(log n log log n/n)=o(1).

Uma condição suficiente seria

    L_D >= (A/B-1/(2 phi(q))) J

para D selecionados em cada n suficientemente grande. Ela implicaria U>=J/(2phi(q))-o(1)>0 por uma quantidade fixa, maior que o orçamento de potências próprias. É mais forte que Legendre, pois impõe massa ponderada de uma classe e torção fixas; não foi demonstrada. Também se pode buscar margem decrescente acima dos erros e do orçamento de potências. Para Legendre completa, falta ainda fechar a faixa finita restante.

## 5. Obstrução: normalizar escalarmente não basta

A prova normaliza a aplicação Poincaré por c_B=prod p^(-floor(gain_p-allowedLoss_p)) em [ShortAndEnough.lean:59–111](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/ShortAndEnough.lean#L59-L111). A identidade de norma [linhas 170–177](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/ShortAndEnough.lean#L170-L177) mostra que o log da norma quadrada muda por 2 log c_B. O Teorema A usa D.a fixo, sem comparar três ordens. O cancelamento algébrico com a parte arquimediana aparece em [ArchimedeanSize.lean:158–173](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ArchimedeanSize.lean#L158-L173).

Se simplesmente criarmos c(z)=prod p^(-e_p(z)) e usarmos o MESMO Poincaré e família de formas, G_p(z) cresce em z. Assim e_p(z)<=e_p(x) e c(z)/c(x) é um inteiro positivo. Isso preserva qualquer certificado anterior de IndexLe, pois multiplica vetores já integralizados por inteiro, sem exigir perda maior. Definição: [TwistedLattice.lean:184–194](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Lattices/TwistedLattice.lean#L184-L194).

Mas a norma quadrada cresce por (c(z)/c(x))²; para família de dimensão j, o log do determinante de Gram muda exatamente por 2j log(c(z)/c(x)). No balanço de altura assinado, a mudança nas valorações racionais e no log real cancela pela fórmula do produto. Isso não equivale a dizer que IndexLe, uma cota não negativa, seja invariante. Conclusão restrita: reescalar a mesma família e reutilizar seu orçamento de índice e norma não dá nova cota inferior para a curvatura dos ganhos. Não se podem subtrair três desigualdades unilaterais para produzir a desigualdade local.

O orçamento bruto da comparação original, dividido pela escala local mbB, é da ordem f a_D log^4 b/(mbB)=phi(q)(A/B)x log^4 b/m. Esse orçamento não é o(1). Uma estimativa melhor precisa correlacionar erros, não apenas reutilizá-los três vezes.

## 6. Decisão de pesquisa

A redução local é válida com D fixo; janela distante e arredondamento não são mais os obstáculos deste esquema. O gargalo é geométrico: construir três objetos genuinamente distintos em ordens b z_-, b z0, b z_+, com comparação de altura e índice comum que produza uma cota INFERIOR para L_D na escala mbB. Não há tal construção no Teorema A tal como enunciado.

Inspecionar ChainValuation.lean, JetExponent.lean e LocalDivisibility.lean para saber se a ordem longa pode variar dentro de uma família de jatos e se relações determinantalmente correlacionadas produzem informação não redutível a reescalamento. É necessária nova proposição geométrica, não outra reformulação da soma alvo. Se a estrutura não permitir, registrar a obstrução e interromper esta direção; não presumir que a variante exista.

## 7. Testes e status

    python research/esmeralda/fixed_data_curvature_test.py

Executado localmente em 10/12/2026: 6 testes aprovados (0.044 s). Aritmética racional exata para identidade de partes positivas, separação das janelas, variação total e erro de arredondamento; ponto flutuante para J e exemplo de pesos unitários. Dados artificiais e pequenos, não parâmetros admissíveis de Alpöge, nem testes da GRH ou da geometria dos levantamentos. Hash Git do código local: e7e82a71541cc3f17ed21b7161bd45def39e05c7.

Nenhum arquivo da prova upstream foi modificado. Nenhum PR, merge ou gasto. A prova em texto ainda não foi formalizada em Lean, e a desigualdade geométrica necessária não foi demonstrada. Originalidade científica não estabelecida.
