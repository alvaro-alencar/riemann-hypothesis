# Etapa 37 — Distribuição pontual da soma centrada em classes de resíduos arbitrárias

10/12/2026. Trabalho iniciado em cab7e815b196141927deb0db14c96c5bd9d8a7af (Etapas 34–35). Na publicação, incorporamos sem sobrescrever o commit concorrente f907b4a1786b864527981b5aff3ddae690efb8fe, Etapa 36, sobre a faixa quase equilibrada. Esta investigação é complementar. Demonstração em texto, incondicional, reutilizando o lema triangular de Kátai e Mertens da Etapa 34. Não é prova de Legendre, RH ou reivindicação de prioridade.

## 1. Enunciado

Sejam X=n², H=2n+1, B=(n+1)², W_n(x)=w((x-X)/H), com o kernel da Etapa 34, e

    A(l)=sum_{d|l,d<=n} lambda(d) log(l/d²),
    A0(l)=sum_{d|l,d<=n} lambda(d).

Fixe q>=1, c mod q. Para p^k||q, j=min(v_p(c),k), com v_p(0)=infinito, defina

    D_{p^k}(c) =
      (1+1/p)/p^k, se j<k e j é par;
      0,           se j<k e j é ímpar;
      p^(-2 ceil(k/2)), se j=k.

Ponha D_q(c)=prod_{p^k||q} D_{p^k}(c), produto vazio 1. Então, sobre todos os inteiros n->infinito,

    sum_{l=c mod q} W_n(l) A(l) = 2 zeta(2) D_q(c) H + o_{q,w}(H),
    sum_{l=c mod q} W_n(l) A0(l) = o_{q,w}(H).

O módulo é fixo. Não se fornece taxa de uniformidade efetiva em q crescente. A distribuição é da soma assinada, não dos primos.

## 2. Congruência e modos não nulos

Para cada d<=n, ponha g=gcd(d,q), M=q/g. A congruência dm=c mod q é impossível se g não divide c. Caso contrário é m=m0 mod M, m0=(c/g)(d/g)^(-1) mod M, tomando m0=0 se M=1. Poisson na progressão dá

    sum_{m=m0 mod M} W_n(dm) log(dm/d²)
      = H/(dM) sum_{h in Z} e(h m0/M - h X/(dM)) ghat_{n,d}(hH/(dM)),

onde e(t)=exp(2pi i t) e ghat é a transformada de w(v) log((X+Hv)/d²), como na Etapa 34.

Para d<=eta n, os modos não nulos, em módulo, somam O_{q,w}(n eta²(1+log(1/eta))+log n), pelas duas integrações por partes da Etapa 34, com M<=q. Para d>=eta n, os modos |h|>K custam O_{q,w,eta}(n/K). Fixe eta,K,q e h!=0. Particione d=g t por g|q e pela classe reduzida t=r mod M, tornando m0 constante. Expanda a indicadora da classe pelos caracteres de Dirichlet (estendidos por zero nos não coprimos; módulo 1 possui o caractere constante 1).

Cada termo tem multiplicativa lambda(t)chi(t), de módulo <=1, após retirar a constante lambda(g), e fase externa e(-h n²/(q t)). O parâmetro beta=-h/q é fixo não nulo. A faixa t está em [eta n/g,n/g], de modo que a versão triangular de Kátai da Etapa 34 se aplica por diferença de somas parciais (limite inferior fixo eta/g e superior <=n). A amplitude em t tem supremo e variação total O_{q,w,eta,h}(1), pelas mesmas derivações de H/d e do peso logarítmico da Etapa 34. Cada modo fixo cancela em o(n). Tome sucessivamente n->infinito, K->infinito, eta->0. O argumento para A0 usa a transformada de w. Os modos não nulos são o(H).

Referência: V. Bergelson et al., A generalization of Kátai's orthogonality criterion with applications, https://doi.org/10.3934/dcds.2019108 . Usamos a prova triangular reproduzida na Etapa 34, não uma hipótese de uniformidade em q. A Etapa 36 oferece controle quantitativo independente para os divisores quase equilibrados.

## 3. Modo zero

Defina b(d)=gcd(d,q) 1_{gcd(d,q)|c}, multiplicativa. Em Re(s)>1,

    F_{q,c}(s)=sum lambda(d)b(d)d^-s
             = zeta(2s)/zeta(s) prod_{p^k||q} L_{p^k,c}(s).

Para j<k,

    L_{p^k,c}(s)=(1+p^-s) sum_{a=0}^j (-1)^a p^a p^(-as).

Para j=k,

    L_{p^k,c}(s)=(1+p^-s) sum_{a=0}^{k-1} (-1)^a p^a p^(-as)
                +p^k (-p^-s)^k.

O último termo vem da cauda geométrica. São polinômios em p^-s de grau <=k, portanto lambda(d)b(d) é convolução de lambda com função de suporte finito nos divisores de q. A estimativa de Mertens da Etapa 34 continua válida, e as caudas de sum lambda(d)b(d)/d e sum lambda(d)b(d) log d/d são O_{A,q}((log n)^-A) para cada A fixo. F_{q,c}(1)=0 e F'_{q,c}(1)=zeta(2) prod L_{p^k,c}(1).

O modo zero de A é

    H/q sum_{d<=n} lambda(d)b(d)/d [2 log(n/d)+O_w(1/n)]
      = 2H/q F'_{q,c}(1)+o(H).

O de A0 é H/q sum_{d<=n}lambda(d)b(d)/d=o(H). Avaliar L em 1 fornece, para j<k, (1+1/p) sum_{a=0}^j(-1)^a; para j=k, (1+1/p)sum_{a=0}^{k-1}(-1)^a+(-1)^k, que vale 1 se k par e 1/p se k ímpar. Logo L/p^k=D_{p^k}(c). Com a seção 2 fica provado o enunciado.

## 4. Mistura de quadrados e paridade

D_q é a distribuição de a²u mod q, escolhendo a>=1 com probabilidade 1/(zeta(2)a²), e u uniformemente nas unidades mod q, independentemente. Os v_p(a) são independentes com massa (1-p^-2)p^(-2t). Para j=2t<k, u induz distribuição uniforme nos phi(p^(k-j)) resíduos de valoração j, cuja massa individual é (1-p^-2)p^-j/phi(p^(k-j))=(1+1/p)p^-k. A cauda 2t>=k tem massa p^(-2 ceil(k/2)). O CRT dá o produto. Assim sum_c D_q(c)=1 e sum_{gcd(c,q)=1} D_q(c)=prod_{p|q}(1-p^-2), recuperando a Etapa 34.

Se E_{q,c}(n) é a parte de A(l)W_n(l) na classe c com lambda(l)=1, então

    E_{q,c}(n)=o_{q,w}(H)

sempre que algum p^k||q satisfaz j=v_p(c)<k ímpar. A soma total é o(H); a parte ímpar é sum_{a²|l}Lambda(l/a²) pela Etapa 35. Se não for zero, l=p b², pois a única valoração ímpar possível é a de p. Há no máximo um inteiro b na janela, cujo comprimento em b é 1/sqrt(p)<1. Sua contribuição, somadas as representações, é ((j+1)/2)log p com j fixo. Logo a parte ímpar é O_{q,w}(1). Portanto toda valoração fixa ímpar de primo fixo cancela na escala H na soma assinada par, inclusive com outras condições fixas de congruência.

Isso NÃO é uma cota da soma de módulos, não permite tomar q crescente a uma potência de n e não resolve E nas classes reduzidas. Se não houver primo na janela, E_{q,c} mais os quadrados próprios ainda devem reproduzir o termo principal. A Etapa 38 mostra que os compostos de seis fatores positivos têm contribuição macroscópica em toda classe reduzida fixa.

## 5. Testes e limitações

Código local_residue_sign_test.py, relatório na Etapa 38. O cabeçalho do código conserva a numeração planejada 36–37 antes do commit concorrente; os arquivos finais são Etapas 37–38, e os bytes do código testado foram preservados. Testes exatos de congruências, Euler, mistura de quadrados e normalização. Sem prova formal do argumento de Poisson, estimativa pontual de primos, originalidade estabelecida ou revisão independente. Legendre em aberto.
